"""Vibration trend classification and onset estimation (stdlib only).

Log-space, robust medians. Active readings exclude floor values (largest
gap in sorted log-values, split only if the lower cluster is absolutely
tiny, else median-1.0). Rules A/B -> insufficient. Rule C tail check
(trailing 2-6 elevated readings, no earlier elevated block) ->
insufficient. Spike: interior peak, recovery/decline, sustained elevated
run, recovery evidence at the end. Step/rise: end shift >= 0.15 log +
persistence test (oscillating bins from operating levels are not a
change); rise vs step from the slope of post-onset bin medians. Onsets
via walkback of 5-reading window medians with a threshold matched to the
change size (rise: just above the baseline envelope; step: halfway to
the new level; spike: 35% of the way), refined per label (step: max
jump; spike: average of walkback and max jump; rise: line intersection
when the walkback lag is large). Unconfirmed changes: brief decaying
tail -> no_change, else insufficient_data.
"""
import json
import math
import os


def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def pct(a, q):
    a = sorted(a)
    return a[min(len(a) - 1, max(0, int(q * len(a))))]


def solve(t, v):
    if not v:
        return "insufficient_data", None
    L = [math.log(x) for x in v]
    n = len(L)
    s = sorted(L)
    bg = 0.0
    bi = -1
    for i in range(n - 1):
        g = s[i + 1] - s[i]
        if g > bg:
            bg = g
            bi = i
    if bg >= 0.8 and math.exp(s[bi]) <= 0.15:
        thr = 0.5 * (s[bi] + s[bi + 1])
    else:
        thr = med(L) - 1.0
        ex = [x for x in v if math.log(x) <= thr]
        if len(ex) * 10 > n and ex and med(ex) > 0.15:
            thr = s[0] - 1.0
    A = [(tt, l) for tt, l in zip(t, L) if l > thr]
    m = len(A)
    if m < 15 or A[-1][0] - A[0][0] < 14:
        return "insufficient_data", None
    gl = [False] * m
    for i in range(m):
        nb = [A[j][1] for j in range(max(0, i - 2), min(m, i + 3)) if j != i]
        if len(nb) >= 3 and abs(A[i][1] - med(nb)) > 0.8:
            gl[i] = True
    K = min(16, max(8, m // 6))
    sz = m // K
    bins = [A[j * sz:(j + 1) * sz] for j in range(K - 1)]
    bins.append(A[(K - 1) * sz:])
    bm = [med([a[1] for a in b]) for b in bins]
    bt = [med([a[0] for a in b]) for b in bins]
    B0 = med(bm[:2])
    E = med(bm[-2:])
    P = max(bm)
    ip = bm.index(P)
    S = E - B0
    M = P - B0
    # ---- Rule C tail check: trailing elevated run, 2-6 readings ----
    env = max(bm[:max(2, K - 3)]) if K > 2 else B0
    NG = [i for i in range(m) if not gl[i]]
    run = []
    for i in reversed(NG):
        if A[i][1] > env + 0.25:
            run.append(i)
        else:
            break
    run.reverse()
    if 2 <= len(run) <= 6:
        before = sum(1 for i in NG if i < run[0] and A[i][1] > env + 0.25)
        if before < 3:
            return "insufficient_data", None
    # ---- spike? ----
    label = None
    D = 0.0
    if M >= 0.38 and ip <= K - 2 and (E - B0 < 0.5 * M or P - E > 0.18):
        best = cur = 0
        cs = ce = 0.0
        bs = 0.0
        for i in range(m):
            if not gl[i] and A[i][1] > B0 + 0.7 * M:
                if cur == 0:
                    cs = A[i][0]
                cur += 1
                ce = A[i][0]
                if cur > best:
                    best = cur
                    bs = ce - cs
            else:
                cur = 0
        t_end = A[-1][0]
        t0 = A[0][0]
        rec_v = [a[1] for a in A
                 if a[0] >= t_end - 0.25 * (t_end - t0) and a[1] < B0 + 0.35 * M]
        rec = len(rec_v)
        tail4 = med([A[i][1] for i in range(max(0, m - 4), m)])
        if best >= 4 and bs >= 2 and rec >= 2 and tail4 - max(rec_v) < 0.25:
            label = "spike_recovery"
            D = M
    if label is None:
        if S < 0.15:
            return "no_change", None
        th = B0 + max(0.12, 0.35 * S)
        r0 = next((j for j in range(K) if bm[j] > th), K - 1)
        post = bm[r0:]
        sp = med(post) - B0
        rp = max(post) - min(post)
        if rp > 0.6 * sp and post[-1] - post[0] < 0.5 * sp:
            return "no_change", None
        label = "step_stable"
        D = S
    # ---- rough onset bin ----
    th = B0 + max(0.12, 0.35 * D)
    r = None
    for j in range(K):
        if bm[j] > th and (j == K - 1 or bm[j + 1] > B0 + 0.10):
            r = j
            break
    if r is None:
        r = ip
    i_r = sum(len(b) for b in bins[:r])
    t_r = bins[r][0][0]
    t_end = A[-1][0]
    # ---- window medians + walkback helper ----
    w = [med([A[j][1] for j in range(i, min(i + 5, m))]) for i in range(m)]

    def walkback(W, start=None):
        if start is None:
            start = i_r
        i0 = start
        for i in range(min(start, m - 1), -1, -1):
            if w[i] <= W:
                i0 = i + 1
                break
        else:
            i0 = 0
        if i0 >= m:
            i0 = m - 1
        return (0.5 * (A[i0 - 1][0] + A[i0][0]) if i0 > 0 else A[0][0]), i0

    wm = []
    for k in range(0, max(0, i_r - 4)):
        wm.append(med([A[j][1] for j in range(k, k + 5)]))
    ew = wm[:max(1, len(wm) // 2)] if wm else []
    spread_e = (pct(ew, 0.9) - pct(ew, 0.1)) if len(ew) >= 5 else 0.0
    post_step = med(bm[-3:])
    post_spike = med(bm[r:r + 2])
    W_rise = B0 + max(0.15, spread_e + 0.02)
    W_mid = B0 + 0.5 * (post_step - B0)
    W_spike = B0 + 0.35 * (post_spike - B0)
    onset_rise, i_rise = walkback(W_rise)
    onset_mid, i_mid = walkback(W_mid)
    onset_spw, i_spw = walkback(W_spike)
    s_mid = next((i for i in range(i_r, m - 1)
                  if w[i] > W_mid and w[i + 1] > W_mid), i_r)
    onset_anchor, i_anchor = walkback(W_mid, s_mid)
    # ---- max-jump edge detector over bins [r-1, r+1] ----
    def max_jump(min_jump):
        lo = sum(len(b) for b in bins[:max(0, r - 1)])
        hi = sum(len(b) for b in bins[:min(K, r + 2)])
        lo = max(6, lo)
        hi = min(m - 7, hi)
        bj = None
        bjv = min_jump
        for j in range(lo, hi):
            jump = (med([A[q][1] for q in range(j, j + 3)]) -
                    med([A[q][1] for q in range(j - 3, j)]))
            if jump > bjv:
                bjv = jump
                bj = j
        if bj is None:
            return None
        return 0.5 * (A[bj - 1][0] + A[bj][0]), bj

    # ---- rise vs step: slope of post-onset bin medians ----
    if label == "step_stable":
        cut = onset_rise + 0.25 * (t_end - onset_rise)
        xs = [bt[j] for j in range(K) if bt[j] > cut]
        ys = [bm[j] for j in range(K) if bt[j] > cut]
        is_rise = False
        if len(xs) >= 2:
            mx = sum(xs) / len(xs)
            my = sum(ys) / len(ys)
            den = sum((x - mx) ** 2 for x in xs)
            if den > 0:
                sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
                if sl * (xs[-1] - xs[0]) > 0.3:
                    is_rise = True
        elif len(bm[r + 1:]) >= 2 and E - med(bm[r + 1:r + 3]) > 0.25:
            is_rise = True
        if is_rise:
            label = "sustained_rise"
    # ---- label-specific onset refinement ----
    onset = onset_rise
    fe = i_rise
    if label == "step_stable":
        mj = max_jump(0.08)
        if mj is not None and abs(mj[0] - onset_anchor) <= 5:
            onset, fe = mj[0], mj[1]
        else:
            onset, fe = onset_anchor, i_anchor
    elif label == "spike_recovery":
        mj = max_jump(0.2)
        if mj is not None:
            onset = 0.5 * (onset_spw + mj[0])
        else:
            onset = onset_spw
        fe = next((i for i in range(m) if A[i][0] >= onset), i_spw)
    elif label == "sustained_rise":
        ew2 = wm[:max(1, len(wm) // 2)] if wm else []
        B_int = pct(ew2, 0.9) if (len(ew2) >= 5 and
                                  pct(ew2, 0.9) - pct(ew2, 0.1) > 0.25) else B0

        def fit(px, py):
            mx = sum(px) / len(px)
            my = sum(py) / len(py)
            den = sum((x - mx) ** 2 for x in px)
            if den <= 0:
                return None
            b = sum((x - mx) * (y - my) for x, y in zip(px, py)) / den
            return my - b * mx, b

        def inter(fb, use_value):
            xs = [med([a[0] for a in b]) for b in fb]
            ys = [med([a[1] for a in b]) for b in fb]
            if len(xs) < 2:
                return None
            if use_value:
                f = fit(xs, [math.exp(y) for y in ys])
                if not f or f[1] <= 0:
                    return None
                res = 0.0
                for x, y in zip(xs, ys):
                    pr = f[0] + f[1] * x
                    if pr <= 0:
                        return None
                    res += (math.log(pr) - y) ** 2
                return res / len(xs), (math.exp(B_int) - f[0]) / f[1], f[1]
            f = fit(xs, ys)
            if not f or f[1] <= 0:
                return None
            res = sum((f[0] + f[1] * x - y) ** 2 for x, y in zip(xs, ys)) / len(xs)
            return res, (B_int - f[0]) / f[1], f[1]

        early = bins[max(0, r - 1):r + 3]
        glob = bins[max(0, r - 1):]
        sane = []
        lag = 0.0
        for use_value in (False, True):
            e = inter(early, use_value)
            if e is None:
                continue
            if not use_value:
                lag = max(0.0, (W_rise - B_int) / e[2]) if e[2] > 0 else 0.0
                lag2 = max(0.0, (W_rise - B0) / e[2]) if e[2] > 0 else 0.0
            g = inter(glob, use_value)
            ts = [x for x in (e[1], g[1] if g else None) if x is not None
                  and A[0][0] <= x <= t_r + 0.25 * (t_end - t_r)]
            if ts:
                sane.append((e[0], sum(ts) / len(ts)))
        if lag2 > 7 and sane:
            sane.sort()
            onset = sane[0][1]
            fe = next((i for i in range(m) if A[i][0] >= onset), i_rise)
    # ---- confirmation ----
    while fe > 0 and (fe < 6 or A[fe - 1][0] - A[0][0] < 10) and m - fe > 7:
        fe += 1
    pre_n = fe
    post_n = m - fe
    pre_span = A[fe - 1][0] - A[0][0] if fe > 0 else 0.0
    post_span = A[-1][0] - A[fe][0] if fe < m else 0.0
    if pre_n >= 6 and pre_span >= 10 and post_n >= 7 and post_span >= 14:
        if label != "sustained_rise":
            onset = 0.5 * (A[fe - 1][0] + A[fe][0]) if fe > 0 else A[0][0]
        return label, onset
    tail = med([A[i][1] for i in range(max(0, m - 4), m)])
    el_t = [A[i][0] for i in range(fe, m) if not gl[i] and A[i][1] > B0 + 0.5 * D]
    el_span = (el_t[-1] - el_t[0]) if el_t else 0.0
    gap_before = A[fe][0] - A[fe - 1][0] if 0 < fe < m else 0.0
    if tail - B0 < 0.12 and (el_span <= 4 or len(el_t) <= 4 or gap_before >= 4):
        return "no_change", None
    return "insufficient_data", None


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for fn in sorted(os.listdir(ind)):
        if not fn.endswith(".in"):
            continue
        with open(os.path.join(ind, fn), "r", encoding="utf-8") as f:
            d = json.load(f)
        label, onset = solve(d["timestamps"], d["values"])
        with open(os.path.join(outd, fn[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
