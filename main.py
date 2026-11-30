"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file from MAKEFUN_INPUT_DIR (default /input),
writes {"label": ..., "onset_time": ...} per matching .out file in
MAKEFUN_OUTPUT_DIR (default /output). Python 3.13 standard library only.

Method (medians for robustness; all thresholds tuned on the 8 dev cases):
  1. Remove low "floor" (inactive) readings: the floor cluster sits well
     below the operating level; split at the largest log-gap whose lower
     side is below 0.2, clamped to at most 0.2 (default threshold 0.15).
  2. Rules A/B: fewer than 15 active readings, or active span under 14
     days, is insufficient_data regardless of shape.
  3. Scan for the earliest level shift with sliding sorted windows
     (O(1) medians per step, fast even at 30,000 readings): a short
     post-window whose median is clearly above both the pre-window
     median and the median of the last 50 pre readings (the long
     baseline stops a local dip followed by recovery, or plain noise,
     from looking like a shift), and whose shift is significant
     against the pre-window scatter (log-shift >= 2.0 x MAD of the
     last 50 pre readings), and whose values mostly exceed the
     pre-window values (Mann-Whitney U). The split must also satisfy
     the confirmation counts (6+ readings before spanning 10+ days,
     7+ at/after onset spanning 14+ days).
  4. Validate the candidate: a persistent shift (final level still up,
     and the elevation still present just past the scan window, so a
     noise fluctuation cannot pass) is step_stable or sustained_rise
     (told apart by whether the level keeps rising after onset: the
     last-third median is >=1.35x the first-third median); an
     elevation that returns to baseline is spike_recovery (needs a
     clear peak, a sustained run of >=4 elevated readings spanning
     >=1 day, then a return to near the pre level); anything else is
     a false alarm and scanning resumes. A second, shorter-window
     scan (5 readings, ratio >= 1.5) catches brief spikes the
     8-window scan cannot see.
  5. With no confirmed change, rule C: a clear upward departure only at
     the very end, with 2-5 elevated active readings inside a window
     under 7 days, is insufficient_data. Otherwise no_change.
"""

import bisect
import json
import math
import os

# Tuned on the 8 public dev examples.
SCAN_W = 8           # readings in the pre/post windows of the main scan
SCAN_RATIO = 1.15    # post-median / median of last 20 pre readings
SCAN_LOCAL = 1.05    # post-median / pre-window median (local guard)
SCAN_U = 0.90        # Mann-Whitney P(post > pre) needed to consider a split
MAD_K = 2.0          # log-shift must be >= MAD_K x MAD of pre window
MAD_FLOOR = 0.015    # MAD floor (log10) for very tight baselines
SPIKE_W = 5          # window for the short-spike scan
SPIKE_RATIO = 1.50   # post-median / median of last 20 pre readings
SPIKE_LOCAL = 1.20   # post-median / pre-window median
SPIKE_U = 0.85       # Mann-Whitney P(post > pre) for the spike scan
PERSIST_RATIO = 1.12  # final-level / pre-level for a persistent shift
PERSIST_U = 0.85     # Mann-Whitney P(final > pre) for a persistent shift
SPIKE_PEAK = 1.40    # peak 5-median / pre-level for a spike
SPIKE_RUN = 1.30     # run/recovery level / pre-level for a spike
SLOPE_RATIO = 1.35   # last-third / first-third post-onset level: sustained vs step
TAIL_ELEV = 1.40     # tail reading / baseline for rule C


def _med_sorted(a):
    n = len(a)
    m = n // 2
    if n % 2:
        return a[m]
    return (a[m - 1] + a[m]) / 2.0


class _Sliding:
    """Sorted multiset with O(log n) insert/remove and O(1) median."""

    def __init__(self, vals):
        self.s = sorted(vals)

    def remove(self, x):
        i = bisect.bisect_left(self.s, x)
        del self.s[i]

    def add(self, x):
        bisect.insort(self.s, x)

    def med(self):
        return _med_sorted(self.s)


def _mw_u(a, b):
    """P(a > b) with ties counted half (Mann-Whitney U / (n*m))."""
    if not a or not b:
        return 0.0
    wins = 0.0
    for x in a:
        for y in b:
            if x > y:
                wins += 1.0
            elif x == y:
                wins += 0.5
    return wins / (len(a) * len(b))


def _floor_threshold(values):
    """Level below which readings count as inactive floor readings."""
    logs = sorted(math.log10(v) for v in values if v > 0)
    best_gap = 0.0
    best_thr = None
    for a, b in zip(logs, logs[1:]):
        if 10.0 ** a < 0.2 and b - a > best_gap:
            best_gap = b - a
            best_thr = 10.0 ** ((a + b) / 2.0)
    if best_thr is not None and best_gap >= 0.3:
        return min(best_thr, 0.2)
    return 0.15


def _active(t, v):
    thr = _floor_threshold(v)
    ta, va = [], []
    for tt, vv in zip(t, v):
        if vv >= thr:
            ta.append(tt)
            va.append(vv)
    return ta, va


def _peak_level(va, k, end):
    """Highest median of any 5 consecutive readings in va[k:end], and
    the start index of that window. The search is bounded to the first
    1000 readings after k: a spike's peak sits near its onset, and an
    unbounded scan is the main cost on 30,000-reading inputs."""
    end = min(end, k + 1000)
    win = _Sliding(va[k:k + 5])
    best = win.med()
    best_i = k
    for i in range(k + 1, end - 4):
        win.remove(va[i - 1])
        win.add(va[i + 4])
        m = win.med()
        if m > best:
            best = m
            best_i = i
    return best, best_i


def _spike_ok(ta, va, k, pre_level):
    """Elevation + recovery after k: a clear peak, a sustained run of
    elevated readings (>=4, spanning >=1 day), then a return to near
    the pre level (>=5 readings spanning >=3 days)."""
    n = len(va)
    peak, peak_i = _peak_level(va, k, n)
    if peak < SPIKE_PEAK * pre_level:
        return False
    # longest run of consecutive readings >= SPIKE_RUN * pre_level
    best_cnt, best_span = 0, 0.0
    cnt = 0
    start = k
    for i in range(k, n):
        if va[i] >= SPIKE_RUN * pre_level:
            if cnt == 0:
                start = i
            cnt += 1
        else:
            if cnt >= 4:
                span = ta[i - 1] - ta[start]
                if cnt > best_cnt:
                    best_cnt, best_span = cnt, span
            cnt = 0
    if cnt >= 4:
        span = ta[n - 1] - ta[start]
        if cnt > best_cnt:
            best_cnt, best_span = cnt, span
    if best_cnt < 4 or best_span < 1.0:
        return False
    # recovery: 5 consecutive readings back near baseline, spanning
    # >=3 days, after the peak
    for j in range(peak_i, n - 4):
        if all(x <= SPIKE_RUN * pre_level for x in va[j:j + 5]):
            if ta[j + 4] - ta[j] >= 3.0:
                return True
    return False


def _refine_onset(ta, va, k, pre_level):
    """Refine the onset to the first clearly elevated reading near k.
    The scan's post-window median is contaminated by future readings,
    so the detected split can sit a few readings before the true
    onset. When the readings at k are already clearly above baseline
    the rise is underway and the detected split stands; otherwise walk
    forward to the first 3-reading median at or above 1.25x the pre
    level within 8 readings. Falls back to the detected split."""
    if _med_sorted(sorted(va[k:k + 3])) >= 1.10 * pre_level:
        return (ta[k - 1] + ta[k]) / 2.0
    thr = 1.25 * pre_level
    hi = min(len(va) - 2, k + 8)
    for i in range(k + 1, hi + 1):
        if _med_sorted(sorted(va[i:i + 3])) >= thr:
            return (ta[i - 1] + ta[i]) / 2.0
    return (ta[k - 1] + ta[k]) / 2.0


def _validate_change(ta, va, k):
    """Validate the candidate split at k. Returns a label or None."""
    n = len(va)
    pre = va[max(0, k - 15):k]
    if len(pre) < 6:
        return None
    pre_level = _med_sorted(sorted(pre))
    # Does the elevation persist just past the scan window? A noise
    # fluctuation that fired the scan is gone within a few readings,
    # while a real change is still up 8 readings later. (Too few
    # readings left to check separately: fall back to the final level.)
    nxt = va[k + 8:k + 16]
    final = va[-10:] if n >= 10 else va[k:]
    final_up = len(final) >= 5 and \
        _med_sorted(sorted(final)) >= PERSIST_RATIO * pre_level and \
        _mw_u(final, pre) >= PERSIST_U
    if len(nxt) >= 3:
        near_up = _med_sorted(sorted(nxt)) >= PERSIST_RATIO * pre_level \
            and _mw_u(nxt, pre) >= 0.80
    else:
        near_up = final_up
    # persistent shift: still up near the onset and at the end
    if near_up and final_up:
        # step vs sustained: does the level keep rising after onset?
        post_t = ta[k:]
        post_v = va[k:]
        span = post_t[-1] - post_t[0]
        if span <= 0:
            return "step_stable"
        cut1 = post_t[0] + span / 3.0
        cut2 = post_t[0] + 2.0 * span / 3.0
        first = [x for tt, x in zip(post_t, post_v) if tt <= cut1]
        last = [x for tt, x in zip(post_t, post_v) if tt >= cut2]
        if len(first) >= 3 and len(last) >= 3:
            if _med_sorted(sorted(last)) >= SLOPE_RATIO * \
                    _med_sorted(sorted(first)):
                return "sustained_rise"
        return "step_stable"
    # spike? a clear peak, a sustained elevated run, then recovery
    if _spike_ok(ta, va, k, pre_level):
        return "spike_recovery"
    return None


def _scan(ta, va, w_pre, w_post, w_long, ratio, local, u_thr):
    """Earliest validated level shift, or None. Plain sorted lists are
    slid by one position per step (bisect + insort are C-level), so the
    per-step cost stays tiny even at 30,000 readings."""
    n = len(va)
    k0 = max(w_pre, 6)
    k1 = n - w_post
    if k1 < k0:
        return None
    pre = sorted(va[k0 - w_pre:k0])
    post = sorted(va[k0:k0 + w_post])
    longw = sorted(va[max(0, k0 - w_long):k0])
    hp = w_pre // 2
    hq = w_post // 2
    for k in range(k0, k1 + 1):
        if k > k0:
            i = bisect.bisect_left(pre, va[k - 1 - w_pre])
            del pre[i]
            bisect.insort(pre, va[k - 1])
            i = bisect.bisect_left(post, va[k - 1])
            del post[i]
            bisect.insort(post, va[k - 1 + w_post])
            if k - 1 - w_long >= 0:
                i = bisect.bisect_left(longw, va[k - 1 - w_long])
                del longw[i]
            bisect.insort(longw, va[k - 1])
        if n - k < 7:
            break
        if ta[k - 1] - ta[0] < 10.0:
            continue
        if ta[-1] - ta[k] < 14.0:
            continue
        mp = pre[hp] if w_pre % 2 else (pre[hp - 1] + pre[hp]) / 2.0
        mq = post[hq] if w_post % 2 else (post[hq - 1] + post[hq]) / 2.0
        ml = _med_sorted(longw)
        if mq < ratio * ml:
            continue
        if mq < local * mp:
            continue
        # significance: the log-shift must stand out from the scatter
        # of the long pre window (MAD), otherwise it is noise or a
        # local dip followed by recovery.
        ml_log = math.log10(ml)
        devs = sorted(abs(math.log10(x) - ml_log) for x in longw)
        mad = _med_sorted(devs)
        if math.log10(mq) - ml_log < MAD_K * max(mad, MAD_FLOOR):
            continue
        if _mw_u(va[k:k + w_post], va[k - w_pre:k]) < u_thr:
            continue
        label = _validate_change(ta, va, k)
        if label is not None:
            pre_level = _med_sorted(sorted(va[max(0, k - 15):k]))
            onset = _refine_onset(ta, va, k, pre_level)
            return label, round(onset, 4)
    return None


def _rule_c(ta, va):
    """Tail-only departure: 2-5 elevated active readings at the very end
    inside a window under 7 days. Returns True when rule C applies."""
    n = len(va)
    if n < 2:
        return False
    # walk the trailing run of elevated readings (vs median of all before)
    j = n - 1
    while j >= 0:
        base = _med_sorted(sorted(va[:j])) if j >= 10 else \
            _med_sorted(sorted(va[:max(j, 1)]))
        if va[j] >= TAIL_ELEV * base:
            j -= 1
        else:
            break
    tail = n - 1 - j
    if tail < 2 or tail > 5:
        return False
    first_tail = j + 1
    if first_tail == 0:
        return False
    mid = (ta[first_tail - 1] + ta[first_tail]) / 2.0
    return (ta[-1] - mid) < 7.0


def classify(t, v):
    """Return (label, onset_time or None)."""
    ta, va = _active(t, v)
    n = len(va)
    if n < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None
    # main scan (8-reading windows)
    found = _scan(ta, va, SCAN_W, SCAN_W, 50,
                  SCAN_RATIO, SCAN_LOCAL, SCAN_U)
    if found is not None:
        return found
    # short-spike scan (5-reading windows, stricter ratio)
    found = _scan(ta, va, SPIKE_W, SPIKE_W, 50,
                  SPIKE_RATIO, SPIKE_LOCAL, SPIKE_U)
    if found is not None:
        return found
    # no confirmed change: rule C, else no change
    if _rule_c(ta, va):
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.loads(f.read())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
