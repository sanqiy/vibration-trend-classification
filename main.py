#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]}  (elapsed days, positive amplitudes)
Writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output):
{"label": ..., "onset_time": ...}

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  For a change, onset_time is the midpoint between the
last reading before the change and the first changed reading; otherwise
null.  Standard library only, deterministic, O(n log n).
"""

import json
import math
import os

LN18 = math.log(1.8)     # floor-split gap / neighbour-nearness threshold
LN3 = math.log(3.0)      # glitch deviation threshold
DELTA = 0.15             # log change significance
SUSTAIN = 0.10           # sustained-confirmation threshold (log)
MIN_ACTIVE = 15          # rule A: fewer than 15 active readings
MIN_SPAN = 14.0          # rule B: active span under 14 days
MIN_PRE_SPAN = 10.0      # confirmed change: >= 6 readings spanning >= 10 d
MIN_POST_SPAN = 14.0     # confirmed change: >= 7 readings spanning >= 14 d


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def split_floor(times, values):
    """Return the indices (time order) that are active readings.

    Inactive periods log low floor readings.  The floor is the lowest
    cluster separated from the rest by a large log-gap.  Take the lowest
    qualifying gap: gap >= ln(1.8), low size >= 2, high size >= 3,
    low median <= 0.35x high median, split point within the lower 85%
    of sorted values.  If no gap reaches ln(1.8), a bridged floor (a
    few intermediate values between floor and active level) still
    splits at the lowest gap >= ln(1.4) when the low cluster is tight
    (log-range under 1.0).  Guards: do not split when the high cluster
    is a single middle spike block, or when the low cluster is a pure
    prefix and the high cluster spans >= 14 days with a ratio under 5x
    (a genuine step/rise).  A blocked gap falls through to the next
    one instead of giving up.
    """
    n = len(values)
    logs = [math.log(v) for v in values]
    order = sorted(range(n), key=lambda i: logs[i])
    slogs = [logs[i] for i in order]
    # The split point normally sits in the lower 85% of sorted values.
    # But an insufficient-data series can be 88% floor (only 8-14
    # active readings), so allow up to 92% -- only when the low
    # cluster is tight (log-range < 0.5), which a real floor is and a
    # noisy baseline is not.  Without the tightness guard, a
    # baseline-vs-spike gap at 86-92% would wrongly split a spike
    # series into "floor + spike".
    limit = int(0.92 * n)
    std_limit = int(0.85 * n)
    if limit < 2:
        return list(range(n))
    for size in range(2, limit + 1):
        gap = slogs[size] - slogs[size - 1]
        if gap < math.log(1.4):
            continue
        # Extended range (above 85%): only a tight low cluster -- a
        # real floor -- may split there.
        if size > std_limit and slogs[size - 1] - slogs[0] >= 0.5:
            continue
        low_idx = order[:size]
        high_idx = order[size:]
        if len(high_idx) < 3:
            continue
        low_med = median([values[i] for i in low_idx])
        # Primary gap (>= ln 1.8): compare against the high cluster's
        # MEDIAN.  A genuine floor sits far below the active level's
        # typical value; a baseline-vs-spike gap has a high median only
        # ~2.7x the low median, so the median test rejects it while a
        # real floor (5-100x) passes easily.  The bridged-floor
        # fallback keeps the bottom-decile test: a drifting floor's
        # high side still holds floor values, so a median comparison
        # would wrongly accept a split inside the floor itself.
        high_low = pct([values[i] for i in high_idx], 0.10)
        high_med = median([values[i] for i in high_idx])
        if gap >= LN18:
            if low_med > 0.35 * high_med:
                continue
        elif low_med > 0.40 * high_low:
            continue
        if gap < LN18 and slogs[size - 1] - slogs[0] >= 1.0:
            continue
        low_times = sorted(times[i] for i in low_idx)
        high_times = sorted(times[i] for i in high_idx)
        span = times[-1] - times[0]
        # Spike guard: high cluster is one middle time-block, low before
        # and after it, spanning under half the total span.
        if (low_times[0] < high_times[0]
                and low_times[-1] > high_times[-1]
                and high_times[-1] - high_times[0] < 0.5 * span
                and not any(high_times[0] < t < high_times[-1]
                           for t in low_times)):
            continue
        # Prefix guard: low is a pure prefix, high spans >= 14 days.
        if (low_times[-1] < high_times[0]
                and high_times[-1] - high_times[0] >= MIN_SPAN
                and high_med < 5.0 * low_med):
            continue
        return sorted(high_idx)
    return list(range(n))


def flag_glitches(logs):
    """Indices whose log-value deviates > ln(3) from the median of its
    +-2 neighbours while both immediate neighbours stay near that
    median (so a step's first reading is never flagged)."""
    n = len(logs)
    bad = set()
    for i in range(1, n - 1):
        neigh = [logs[j] for j in (i - 2, i - 1, i + 1, i + 2)
                 if 0 <= j < n]
        if len(neigh) < 3:
            continue
        med = median(neigh)
        if abs(logs[i] - med) <= LN3:
            continue
        if (abs(logs[i - 1] - med) > LN18
                or abs(logs[i + 1] - med) > LN18):
            continue
        bad.add(i)
    return bad


def smooth(logs):
    """Running median, window 5, on log-values."""
    n = len(logs)
    out = []
    for i in range(n):
        lo = max(0, i - 2)
        hi = min(n, i + 3)
        out.append(median(logs[lo:hi]))
    return out


def pct(xs, q):
    """q-th percentile (0..1) of xs, nearest-rank."""
    s = sorted(xs)
    if not s:
        return 0.0
    k = min(len(s) - 1, max(0, int(q * len(s))))
    return s[k]


def scan_candidates(sm, cl, ct):
    """Yield candidate onset indices in order.

    Pre level: median of up to 12 preceding smoothed readings (the
    local level -- a longer window drags in earlier operating-level
    blocks and misjudges the current level).  Breakout: the post level
    must exceed the 90th percentile of the preceding 40 smoothed
    readings (x1.08) -- a switch back to a previously seen level is a
    recurring operating level, not a change, while a percentile (not
    the max) is robust to a brief restart transient inflating the
    reference.  The 10th percentile of the next 20 readings must stay
    above the pre level: a high block that drops back within ~20
    readings fails it.
    Level path (step / rise): the next 6 smoothed readings sit > DELTA
    above the pre median, the next 10 stay > SUSTAIN above it, and even
    the 10th percentile of the next 20 stays > 0.10 above it.  (A
    12-reading trigger was tried: it fires false early candidates on
    two-level blocks, because the longer window pulls in future high
    readings -- reverted.)
    Spike path: a clear peak (> 0.35 log over pre, above every level
    seen before) with at least 3 raw elevated readings spanning
    >= 1.5 days in the next 10 (3, not 4: a genuine spike can have
    only 3 readings above pre+0.20 when sampling is sparse; a
    restart transient is 2 readings, so 3 is still safe).  Spikes
    fail the level path by design (they recover), so they need their
    own path.
    """
    n = len(sm)
    for i in range(6, n - 6):
        pre = median(sm[max(0, i - 12):i])
        post6 = median(sm[i:i + 6])
        if post6 - pre <= DELTA:
            continue
        # The candidate reading itself must show the departure: without
        # this, one high noise reading inside the post window can pull
        # the post median up and fire the candidate a reading early.
        # The bar is 0.04, not 0.08: an accelerating rise's first
        # post-onset reading sits only ~0.04 above the pre level, and
        # blocking it delays the onset by a whole sampling gap.
        if sm[i] - pre <= 0.04:
            continue
        ref = pct(sm[max(0, i - 40):i], 0.90)
        if (median(sm[i:i + 10]) - pre > SUSTAIN
                and pct(sm[i:i + 40], 0.10) - pre > 0.05
                and post6 - ref > math.log(1.08)):
            yield i, pre
            continue
        peak6 = max(sm[i:i + 6])
        if peak6 - pre <= 0.35:
            continue
        if peak6 - ref <= math.log(1.08):
            continue
        # The first elevated reading must be at or just after the
        # candidate index: with sparse sampling a "next 10 readings"
        # window can reach across a long gap and capture a later,
        # genuine spike, attributing it to this (wrong, earlier)
        # onset.  sm[i] is already elevated, so the first elevated
        # raw reading is never more than 2 indices after i.
        elev_idx = [j for j in range(i, min(n, i + 10))
                    if cl[j] > pre + 0.20]
        if (len(elev_idx) >= 3 and elev_idx[0] <= i + 2
                and ct[elev_idx[-1]] - ct[elev_idx[0]] >= 1.5):
            yield i, pre


def confirmed(times, i):
    return (times[i - 1] - times[0] >= MIN_PRE_SPAN
            and times[-1] - times[i] >= MIN_POST_SPAN)


def classify_label(sm, cl, ct, i, pre_med):
    """spike / rise / step / no_change for a confirmed candidate.
    The spike test uses raw cleaned readings: >= 3 elevated readings
    spanning >= 1.5 days (multi-reading, multi-day), so a brief
    transient can never qualify."""
    post = sm[i:]
    n_post = len(post)
    early = median(post[:5])
    end = median(post[-5:])
    peak = max(post)
    elev = [(ct[j], cl[j]) for j in range(i, len(sm))
            if cl[j] > pre_med + 0.20]
    if (peak - pre_med > 0.25 and end - pre_med < 0.35
            and peak - end > 0.3 and len(elev) >= 3
            and elev[-1][0] - elev[0][0] >= 1.5):
        return "spike_recovery"
    mid = median(post[n_post // 3: 2 * n_post // 3]) if n_post >= 9 else early
    late = 0.0
    if n_post >= 10:
        late = median(post[-5:]) - median(post[n_post - 10:n_post - 5])
    if end - early > 0.3 and (end - mid > 0.10 or late > 0.08):
        return "sustained_rise"
    if end - pre_med > DELTA:
        return "step_stable"
    return "no_change"


def rule_c_holds(active_times, clean_pos, sm):
    """Rule C: a clear upward departure only at the very end, 2-5
    elevated readings, last active time minus the midpoint between the
    last pre-departure active time and the first elevated tail time
    under 7 days.  A restart transient, a return to an earlier high
    regime, or a lone glitch does not trigger it."""
    n = len(sm)
    for k in (2, 3, 4, 5):
        if n - k < 6:
            continue
        tail = sm[n - k:]
        pre = sm[:n - k]
        tail_med = median(tail)
        pre_med = median(pre[-12:])
        # A "clear" departure: 0.25 log, not 0.15 -- a noisy tail can
        # sit 0.19 above its pre median by chance, and that is not a
        # clear departure.  Genuine rule-C tails rise 0.3-0.8.
        if tail_med - pre_med <= 0.25:
            continue
        if tail_med - median(pre) <= 0.25:
            continue
        if min(tail) <= pre_med + 0.15:
            continue
        # stays elevated, not decaying
        if (tail[-1] < tail[0] - 0.05
                and median(tail[-2:]) < median(tail[:2]) - 0.05):
            continue
        # not a return to an earlier high regime
        if any(median(pre[s:s + 6]) >= tail_med - 0.10
               for s in range(0, len(pre) - 5)):
            continue
        first_tail_active = clean_pos[n - k]
        if first_tail_active == 0:
            continue
        mid = 0.5 * (active_times[first_tail_active - 1]
                     + active_times[first_tail_active])
        if active_times[-1] - mid < 7.0:
            return True
    return False


def classify_case(timestamps, values):
    n = len(timestamps)
    if n < 4:
        return "insufficient_data", None
    active_idx = split_floor(timestamps, values)
    at = [timestamps[i] for i in active_idx]
    av = [math.log(values[i]) for i in active_idx]
    # Rules A / B on the active set (glitches count as timestamps).
    if len(at) < MIN_ACTIVE or at[-1] - at[0] < MIN_SPAN:
        return "insufficient_data", None
    bad = flag_glitches(av)
    clean_pos = [p for p in range(len(at)) if p not in bad]
    ct = [at[p] for p in clean_pos]
    cl = [av[p] for p in clean_pos]
    sm = smooth(cl)
    for i, pre_med in scan_candidates(sm, cl, ct):
        if not confirmed(ct, i):
            continue
        label = classify_label(sm, cl, ct, i, pre_med)
        if label == "no_change":
            # e.g. a brief transient: keep scanning for a real change
            continue
        onset = round(0.5 * (ct[i - 1] + ct[i]), 4)
        return label, onset
    if rule_c_holds(at, clean_pos, sm):
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    inputs = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in inputs:
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as f:
                data = json.loads(f.read())
            label, onset = classify_case(data["timestamps"],
                                         data["values"])
        except Exception:
            label, onset = "insufficient_data", None
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
