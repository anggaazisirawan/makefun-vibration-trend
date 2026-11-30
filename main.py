"""Vibration trend classification and onset estimation.

Reads one case (a JSON line with `timestamps` and `values`) from MAKEFUN_INPUT_DIR
and writes {"label", "onset_time"} to MAKEFUN_OUTPUT_DIR with the same stem.
"""
import json
import math
import os
import sys


# ---------- numeric helpers (standard library only) ----------

def quantile(xs, p):
    s = sorted(xs)
    if not s:
        return None
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    return s[i] + (s[j] - s[i]) * (k - i)


def median(xs):
    return quantile(xs, 0.5)


def lsq(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 1e-12:
        return (my, 0.0)
    s = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return (my - s * mx, s)


# ---------- signal preparation ----------

def active_readings(ts, vs):
    """Drop low inactive (floor) readings; fall back to all when that leaves few."""
    q75 = quantile(vs, 0.75)
    if not q75 or q75 <= 0:
        return list(zip(ts, vs))
    floor = q75 / 8.0
    act = [(t, v) for t, v in zip(ts, vs) if v > floor]
    return act if len(act) >= 6 else list(zip(ts, vs))


def drop_glitches(act):
    """Drop a lone reading far above quiet neighbours (an isolated sensor glitch)."""
    n = len(act)
    keep = []
    for i, (t, v) in enumerate(act):
        lo, hi = max(0, i - 3), min(n, i + 4)
        neigh = [act[j][1] for j in range(lo, hi) if abs(j - i) > 1]
        if len(neigh) >= 2:
            m = median(neigh)
            if v > 2.5 * m and all(act[j][1] < 0.55 * v for j in (i - 1, i + 1) if 0 <= j < n):
                continue
        keep.append((t, v))
    return keep if len(keep) >= 8 else act


def level_curve(act):
    """Local 70th percentile of log value: a baseline robust to cycle lows and noise."""
    t0, t1 = act[0][0], act[-1][0]
    span = t1 - t0
    step = max(0.5, span / 160.0)
    half = min(4.0, max(2.5, span / 40.0))
    n = int(span / step) + 1
    gts, gys = [], []
    j = 0
    for i in range(n):
        g = t0 + i * step
        while j < len(act) and act[j][0] < g - half:
            j += 1
        k = j
        w = []
        while k < len(act) and act[k][0] <= g + half:
            w.append(math.log(act[k][1]))
            k += 1
        if len(w) >= 2:
            gts.append(g)
            gys.append(quantile(w, 0.7))
    return gts, gys, span


def two_segment(gts, gys, min_frac=0.10):
    """Best upward piecewise-constant split: (index, left, right)."""
    n = len(gts)
    lo = max(4, int(n * min_frac))
    hi = min(n - 4, int(n * (1 - min_frac)))
    best = None
    for j in range(lo, hi + 1):
        a, b = gys[:j], gys[j:]
        if len(a) < 4 or len(b) < 4:
            continue
        ma, mb = median(a), median(b)
        sse = sum((x - ma) ** 2 for x in a) + sum((x - mb) ** 2 for x in b)
        if best is None or sse < best[3]:
            best = (j, ma, mb, sse)
    return best


def tail_slope(gts, gys):
    n = len(gts)
    k = max(5, n // 4)
    return lsq(gts[-k:], gys[-k:])[1]


# ---------- onset from raw readings ----------

def sustained_crossing(act, threshold, start_t, need=2, look=3):
    """First reading after start_t above threshold that stays above it.

    Returns the onset as the midpoint between it and the reading before it.
    """
    n = len(act)
    for i in range(n):
        t, v = act[i]
        if t < start_t or v <= threshold:
            continue
        tail = [act[j][1] for j in range(i + 1, min(n, i + 1 + look))]
        if len(tail) >= need and sum(1 for x in tail if x > threshold) >= need:
            return t if i == 0 else 0.5 * (act[i - 1][0] + t)
    return None


def before_after(act, t_split, lo, hi):
    """Onset for a level shift: best split of the readings inside [lo, hi]."""
    idx = [i for i, (t, _) in enumerate(act) if lo <= t <= hi]
    if len(idx) < 6:
        return None
    best = None
    for p in range(3, len(idx) - 2):
        i = idx[p]
        left = [act[j][1] for j in idx[:p]]
        right = [act[j][1] for j in idx[p:]]
        score = math.log(median(right) / median(left))
        if best is None or score > best[0]:
            best = (score, i)
    return None if best is None else 0.5 * (act[best[1] - 1][0] + act[best[1]][0])


def confirmed(act, onset, spike=False):
    """The brief's confirmation rule for a real change."""
    pre = [t for t, _ in act if t < onset]
    post = [t for t, _ in act if t >= onset]
    if len(act) < 15 or act[-1][0] - act[0][0] < 14:
        return False
    if len(pre) < 6 or pre[-1] - pre[0] < 10:
        return False
    if len(post) < 7 or post[-1] - post[0] < 14:
        return False
    if spike:
        hi = median([v for _, v in act])
        early = [v for t, v in act if onset <= t <= onset + 14]
        late = [v for t, v in act if t >= act[-1][0] - 14]
        if early and late and not (median(early) > 1.2 * hi and median(late) < 1.35 * median(early)):
            return False
    return True


# ---------- the classifier ----------

def analyse(ts, vs):
    act = drop_glitches(active_readings(ts, vs))
    span = act[-1][0] - act[0][0]
    if len(act) < 15 or span < 14:          # rules A and B
        return ("insufficient_data", None)

    gts, gys, span = level_curve(act)
    n = len(gts)
    if n < 10:
        return ("insufficient_data", None)

    pre_early = median(gys[:max(3, n // 4)])          # early baseline (log)
    end = median(gys[-max(3, n // 8):])               # last stretch (log)
    pk = max(range(n), key=lambda i: gys[i])
    peak_t, peak = gts[pk], gys[pk]
    loc = [y for t, y in zip(gts, gys) if peak_t - 30.0 <= t <= peak_t - 4.0]
    pre_loc = median(loc) if len(loc) >= 3 else pre_early
    end_t = gts[-1]

    tail = tail_slope(gts, gys)
    prior = [y for t, y in zip(gts, gys) if end_t - 28.0 <= t <= end_t - 10.0]
    prior_m = median(prior) if prior else pre_early

    # 1. sustained rise: keeps climbing through the end
    rising_tail = tail * 25.0 > math.log(1.20) or (end - prior_m) > math.log(1.25)
    if end - pre_early > math.log(1.5) and rising_tail and peak_t >= end_t - 0.18 * span:
        onset = sustained_crossing(act, math.exp(pre_early + math.log(1.2)), gts[0])
        if onset is None:
            onset = before_after(act, 0.5 * (gts[0] + end_t), gts[0], end_t)
        if onset is not None and confirmed(act, onset):
            return ("sustained_rise", onset)
        return ("insufficient_data", None)

    # 2. spike: an elevation that comes back toward the earlier baseline
    uplift = peak - pre_loc
    if uplift > math.log(1.35) and peak_t < end_t - 0.05 * span:
        recovered = (peak - end) / uplift
        if recovered >= 0.45:
            thr = math.exp(pre_loc + 0.4 * uplift)
            onset = sustained_crossing(act, thr, max(gts[0], peak_t - 40.0))
            if onset is not None and confirmed(act, onset, spike=True):
                return ("spike_recovery", onset)
            return ("insufficient_data", None)

    # 3. step: an upward shift that holds to the end
    seg = two_segment(gts, gys)
    if seg is not None:
        j, ml, mr, _ = seg
        if mr - ml > math.log(1.15) and end >= mr - math.log(1.12):
            pre, post = math.exp(ml), math.exp(mr)
            onset = before_after(act, gts[j], gts[max(0, j - 8)], gts[min(n - 1, j + 8)])
            if onset is None:
                onset = sustained_crossing(act, math.sqrt(pre * post), gts[0])
            if onset is not None and confirmed(act, onset):
                return ("step_stable", onset)
            # a departure too late to confirm is a rule-C case
            return ("insufficient_data", None)

    # 4. no real change, unless only the very end departs
    if end - pre_early > math.log(1.22):
        onset = sustained_crossing(act, math.exp(pre_early + math.log(1.2)), gts[0])
        if onset is not None and onset > end_t - 12.0:
            return ("insufficient_data", None)
    return ("no_change", None)


# ---------- entry point ----------

def main(argv):
    if len(argv) == 3:
        inp, outp = argv[1], argv[2]
    else:
        ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
        outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        stem = os.path.splitext(os.path.basename(argv[1] if len(argv) > 1 else argv[0]))[0]
        inp = os.path.join(ind, stem + ".in")
        outp = os.path.join(outd, stem + ".out")
    with open(inp, "r", encoding="utf-8") as f:
        d = json.loads(f.read().strip())
    ts, vs = d["timestamps"], d["values"]
    label, onset = analyse(ts, vs)
    if label in ("no_change", "insufficient_data") or onset is None:
        onset = None
    else:
        onset = min(max(float(onset), ts[0]), ts[-1])
        onset = round(onset, 4)
    with open(outp, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(sys.argv)
