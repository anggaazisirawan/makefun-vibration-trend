# Vibration trend classification and onset estimation

A single-file, standard-library Python program for make.fun's
["Vibration Trend Classification and Onset Estimation"](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
bounty.

It reads one case (an irregularly sampled vibration series: elapsed days and
amplitudes) and answers with the series' trend label and the time its baseline
first departed:

- `sustained_rise` — the baseline keeps rising through the end of the record.
- `step_stable` — the baseline moves to a persistent higher level.
- `spike_recovery` — a genuine elevation that peaks and then recovers.
- `no_change` — nothing but negligible drift, cycles and temporary effects.
- `insufficient_data` — rules A, B and C of the brief (too few active
  readings, too short an active span, or a departure only at the very end).

## How it works

1. **Active readings.** Low inactive (floor) readings are dropped with a
   threshold taken from the series' own upper quartile, and isolated
   single-reading glitches are removed.
2. **Baseline.** A local 70th percentile of log amplitude over a short time
   window estimates the baseline while staying robust to daily or weekly
   cycles, heavy-tailed noise and restart transients.
3. **Shape.** The baseline curve is compared early-to-late and over its best
   upward split: a rise that keeps climbing to the end is `sustained_rise`, an
   elevation that decays back toward the earlier baseline is
   `spike_recovery`, and a level that shifts and holds is `step_stable`.
4. **Onset.** The onset is taken from the raw readings — the first sustained
   crossing of a threshold between the two levels — reported as the midpoint
   of the adjacent readings that bracket it, which is what the checker's
   tolerance is defined against.
5. **Confirmation.** The brief's confirmation rule (15 active readings over
   14 days, 6 before the onset over 10 days, 7 after it over 14 days) decides
   whether a departure is a real change or `insufficient_data`.

## Run

The program is a program/v1 entry: `main.py` reads `$MAKEFUN_INPUT_DIR/<case>.in`
(default `/input`) and writes `$MAKEFUN_OUTPUT_DIR/<case>.out` (default
`/output`).

```sh
MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3 main.py dev-1
```

Local check of every public example:

```sh
for i in 1 2 3 4 5 6 7 8; do
  MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=out python3 main.py dev-$i
done
```

Each case must finish inside 1.2 s; the whole run is O(n log n) in the
number of readings (at most 30,000) and needs no third-party package.
