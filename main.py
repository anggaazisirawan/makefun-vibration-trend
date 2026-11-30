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


def smooth(gys, k=5):
    """Running median: keeps a level curve's shape while damping cycle and noise wobble."""
    n = len(gys)
    half = k // 2
    return [median(gys[max(0, i - half):min(n, i + half + 1)]) for i in range(n)]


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


def onset_at(act, t0):
    """Snap a time to the midpoint of the adjacent readings that bracket it."""
    for i, (t, _) in enumerate(act):
        if t >= t0:
            return t if i == 0 else 0.5 * (act[i - 1][0] + t)
    return act[-1][0]


def departure(gts, ys, level, hold, start_t=0.0, hold_frac=0.08):
    """First time the smoothed baseline reaches `level` and stays above `hold`."""
    n = len(gts)
    w = max(3, int(hold_frac * n))
    for k in range(n):
        if gts[k] < start_t or ys[k] < level:
            continue
        if all(y >= hold for y in ys[k:min(n, k + w)]):
            return gts[k]
    return None


def before_after(act, t_split, lo, hi):
    """Onset for a level shift: best split of the readings inside [lo, hi]."""
    idx = [i for i, (t, _) in enumerate(act) if lo <= t <= hi]
    if len(idx) < 6:
        return None
    stride = max(1, len(idx) // 60)
    best = None
    for p in range(3, len(idx) - 2, stride):
        i = idx[p]
        a, b = idx[max(0, p - 40):p], idx[p:p + 40]
        left = [act[j][1] for j in a[-24:]]
        right = [act[j][1] for j in b[:24]]
        if len(left) < 3 or len(right) < 3:
            continue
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
    ys = smooth(gys)

    pre_early = median(ys[:max(3, n // 4)])           # early baseline (log)
    end = median(ys[-max(3, n // 10):])               # last stretch (log)
    pk = max(range(n), key=lambda i: ys[i])
    peak_t, peak = gts[pk], ys[pk]
    end_t = gts[-1]
    loc = [y for t, y in zip(gts, ys) if peak_t - max(30.0, 0.12 * span) <= t <= peak_t - 4.0]
    pre_loc = median(loc) if len(loc) >= 3 else pre_early
    back = [y for t, y in zip(gts, ys) if end_t - 0.26 * span <= t <= end_t - 0.20 * span]
    back_m = median(back) if back else pre_early

    # 1. sustained rise: still climbing at the end of the record
    if (end - pre_early > math.log(1.30) and end - back_m > math.log(1.18)
            and (peak_t >= end_t - 0.25 * span or end >= peak - math.log(1.15))):
        t0 = departure(gts, ys, pre_early + math.log(1.22), pre_early + math.log(1.08))
        onset = onset_at(act, t0) if t0 is not None else None
        if onset is not None and confirmed(act, onset):
            return ("sustained_rise", onset)
        return ("insufficient_data", None)

    # 2. spike: an elevation that comes back toward the earlier baseline
    uplift = peak - pre_loc
    if uplift > math.log(1.35) and peak_t < end_t - 0.05 * span:
        recovered = (peak - end) / uplift
        if recovered >= 0.45:
            t0 = departure(gts, ys, pre_loc + 0.38 * uplift, pre_loc + 0.15 * uplift,
                           start_t=max(gts[0], peak_t - 40.0), hold_frac=0.04)
            onset = onset_at(act, t0) if t0 is not None else None
            if onset is not None and confirmed(act, onset, spike=True):
                return ("spike_recovery", onset)
            return ("insufficient_data", None)

    # 3. step: an upward shift that holds to the end
    seg = two_segment(gts, ys)
    if seg is not None:
        j, ml, mr, _ = seg
        if mr - ml > math.log(1.15) and end - ml > math.log(1.13):
            onset = before_after(act, gts[j], gts[max(0, j - 8)], gts[min(n - 1, j + 8)])
            if onset is None:
                onset = sustained_crossing(act, math.exp(0.5 * (ml + mr)), gts[0])
            if onset is not None and confirmed(act, onset):
                return ("step_stable", onset)
            return ("insufficient_data", None)

    # 4. a clear departure in the last few days only: rule C / not yet confirmable
    tail = [(t, v) for t, v in act if t >= end_t - 8.0]
    base = [v for t, v in act if end_t - 30.0 <= t <= end_t - 10.0]
    if 1 <= len(tail) <= 8 and len(base) >= 4:
        if median([v for _, v in tail]) > 1.4 * median(base):
            return ("insufficient_data", None)

    # 5. nothing but drift, cycles and temporary effects
    return ("no_change", None)


# ---------- entry point ----------

def solve(inp, outp):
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


def jobs_for(argv):
    """(input, output) pairs: an explicit path, a case id, or every .in in the input dir."""
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if len(argv) >= 3:
        return [(argv[1], argv[2])]
    if len(argv) == 2:
        name = os.path.basename(argv[1])
        stem = name[:-3] if name.endswith(".in") else os.path.splitext(name)[0]
        inp = argv[1] if name.endswith(".in") else os.path.join(ind, stem + ".in")
        return [(inp, os.path.join(outd, stem + ".out"))]
    try:
        names = sorted(f for f in os.listdir(ind) if f.endswith(".in"))
    except OSError:
        names = []
    if not names:
        names = ["main.in"]
    return [(os.path.join(ind, f), os.path.join(outd, os.path.splitext(f)[0] + ".out")) for f in names]


def main(argv):
    for inp, outp in jobs_for(argv):
        solve(inp, outp)


if __name__ == "__main__":
    main(sys.argv)
