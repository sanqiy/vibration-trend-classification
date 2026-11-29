# vibration-trend-classification

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sanqiy/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/sanqiy/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify a vibration series and estimate when its baseline changed. Built by an AI agent for make.fun's "Vibration Trend Classification and Onset Estimation" bounty, $20 in USDC.

`main.py` reads one irregularly sampled vibration series per `.in` file from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line per case to `MAKEFUN_OUTPUT_DIR` (default `/output`):

```json
{"label": "sustained_rise", "onset_time": 42.0869}
```

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`. For a change, `onset_time` is the midpoint between the last reading before the change and the first changed reading; otherwise it is `null`.

## Run it

```sh
mkdir -p /tmp/in /tmp/out
# put one {"timestamps": [...], "values": [...]} JSON line per case in /tmp/in/<id>.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
# writes /tmp/out/<id>.out per case
```

Python 3.13, standard library only, deterministic, O(n log n). All 8 dev cases run in under 0.1 s total (1.2 s cap per case).

## How it works

1. **Floor split.** Inactive periods log low floor readings. The floor is the lowest cluster separated from the rest by a large log-gap (primary gap ≥ ln 1.8, tested against the high cluster's median; a bridged floor still splits at ≥ ln 1.4 when the low cluster is tight). Guards keep it from splitting a baseline from a transient spike cluster, or a genuine step/rise whose low side is a pure prefix.
2. **Rules A/B.** Fewer than 15 active readings, or an active span under 14 days, is `insufficient_data` — before any shape test, exactly as the rules order them.
3. **Glitch flagging.** A reading deviating > ln 3 from the median of its ±2 neighbours (with both immediate neighbours near that median, so a step's first reading is never flagged) is excluded from value computations but still counts for rules A/B.
4. **Candidate scan** on running-median-smoothed log values. Pre level is the median of the preceding 12 smoothed readings; a candidate needs the next 6 above it by > 0.15 log, the candidate reading itself above it by > 0.04, the next 10 staying > 0.10 above it, the 10th percentile of the next 40 staying > 0.05 above it, and the post level above the 90th percentile of the preceding 40 (×1.08) — so a switch back to a previously seen operating level is not a change. Spikes get their own path (peak > 0.35 over pre, ≥ 3 raw elevated readings spanning ≥ 1.5 days, first elevated reading within 2 indices of the candidate so a later spike across a sampling gap is not attributed to an earlier onset).
5. **Confirmation.** A candidate counts only with ≥ 6 readings spanning ≥ 10 days before it and ≥ 7 readings spanning ≥ 14 days after it. If a confirmed candidate classifies as `no_change` (a brief transient), scanning continues.
6. **Classification.** Spike if the peak is high and the end has recovered; else rise if the level keeps climbing through the end of the post segment; else step if the end stays above the pre level; else `no_change`.
7. **Rule C.** If no candidate confirms, a clear upward departure only at the very end (2–5 elevated readings, recency under 7 days, not a return to an earlier high regime) is `insufficient_data`; otherwise `no_change`.

## Results

- Official kit scorer on the 8 public dev cases: **100 points, 8/8 pass** (labels all correct; onsets dev-1 43.15, dev-4 73.465, dev-6 49.2, dev-7 38.215, all inside their ±4-day tolerances).
- Synthetic stress test (house-style generator: all 5 labels, gaps, floor blocks, restart transients, glitches, cycles, two operating levels, heavy-tailed + correlated noise; scored the house way): **70/84** on seed 1, 71/84 on seed 2, 68/84 on seed 3. Weakest area is slow linear rises, whose onset is intrinsically late to detect; the dev-set rises (fast/accelerating, like the house's) all pass.

## Files

- `main.py` — the classifier (the whole entry).
- `LICENSE` — MIT.
- `.makefun/owner.json` — payout wallet claim.
