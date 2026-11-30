# VIBRA — Vibration Trend Classification and Onset Estimation

[![Vibration Trend Classification and Onset Estimation](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ahmadcrypto/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ahmadcrypto/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A from-scratch vibration trend classifier, written for the make.fun bounty
"Vibration Trend Classification and Onset Estimation" ($20, winner-take-all),
which closes Sunday 6 December 2026 at 21:00 WIB.

## What it does

`main.py` (Python 3.13, standard library only) reads one JSON line per `.in`
file from `$MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
per matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (default `/output`):

```json
{"label": "step_stable", "onset_time": 74.088}
```

Five labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`. The onset is the moment the baseline first departs
(for a step, the start of the transition), reported as the midpoint of the
two active readings bracketing the departure, refined to the first clearly
elevated reading near the detected split.

## How it works

All decisions use medians, so heavy tails and correlated noise cannot drag
the answer around:

1. **Floor removal.** Inactive readings sit in a low cluster well below the
   operating level. The threshold is the largest log-gap whose lower side
   is below 0.2 (clamped to at most 0.2; default 0.15 when no clear gap
   exists). Everything below it is ignored as inactive.
2. **Rules A/B.** Fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data` regardless of shape.
3. **Split scan.** Sliding sorted windows (O(1) medians per step, fast even
   at 30,000 readings) look for the earliest level shift: the post-window
   median must beat both the pre-window median and the median of the last
   50 pre readings, the log-shift must stand out from the pre-window
   scatter (≥ 2.0× MAD, so a local dip followed by recovery, or plain
   noise, never looks like a shift), and the post values must mostly
   exceed the pre values (Mann-Whitney U ≥ 0.90). The split must also
   satisfy the confirmation counts (6+ readings before spanning 10+
   days, 7+ at/after onset spanning 14+ days).
4. **Validation.** A candidate is accepted only if the elevation is still
   present just past the scan window and at the end of the series
   (step/sustained), or shows a clear peak, a sustained elevated run
   (≥4 readings) and a return to baseline (spike). Anything else is a
   false alarm and scanning resumes. A second, shorter-window scan
   (5 readings, ratio ≥ 1.5) catches brief spikes the 8-window scan
   cannot see. Step vs sustained: the last-third median of the
   post-onset level is ≥ 1.35× the first-third median for a sustained
   rise.
5. **Rule C.** With no confirmed change, a clear upward departure only at
   the very end (2–5 elevated active readings inside a window under
   7 days) is `insufficient_data`; otherwise `no_change`.

Deterministic: no randomness, no wall-clock use, no dict-order dependence —
two runs on the same input write byte-identical output.

## Results on the 8 public dev examples

| case | expected | got | onset error |
|------|----------|-----|-------------|
| dev-1 | sustained_rise 42.0869 | sustained_rise 42.0869 | 0.00 d |
| dev-2 | no_change | no_change | — |
| dev-3 | insufficient_data | insufficient_data | — |
| dev-4 | step_stable 74.088 | step_stable 74.088 | 0.00 d |
| dev-5 | no_change | no_change | — |
| dev-6 | step_stable 50.9925 | step_stable 48.195 | −2.80 d |
| dev-7 | spike_recovery 38.9931 | spike_recovery 38.215 | −0.78 d |
| dev-8 | no_change | no_change | — |

**8/8** against the official checker. Worst-case runtime on a synthetic
30,000-reading flat series is ~135 ms of CPU time (limit 1,200 ms per
case), and two runs on all 8 dev examples are byte-identical.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 main.py
```
