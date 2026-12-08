# 0/1 Knapsack Blitz solver (Python 3.13, stdlib only).
#
# Reads the batch from /input/<id>.in, writes one answer per case to
# /output/<id>.out.  Exact solver; per case it picks the fastest exact
# method the case's shape allows:
#   * every usable item fits            -> their total value
#   * tiny work (n * dim <= 4096)      -> plain array DP (weight/value)
#   * otherwise                         -> sparse Pareto frontier, with a
#     step budget, a size cap and a projected-cost abort; on abort it falls
#     back to the cheapest available exact method (DP over weight, DP over
#     value, or meet-in-the-middle for n <= 30).
# The frontier is exact: it keeps, per weight, the best value seen, prunes
# every dominated pair, and merges the old and the shifted streams in one
# pass.  It is fast whenever the frontier stays small (the common case);
# the guards keep it from ever being slower than the array DP by much, and
# from exploding on near-proportional values (where every subset is Pareto
# optimal and the frontier would grow exponentially).

import os


def _reduce(items, W):
    # Keep, per weight class w, only the top W//w values: at most that many
    # items of weight w can ever fit, and among them the highest values are
    # always at least as good.  Exact.
    groups = {}
    for w, v in items:
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    out = []
    ap = out.append
    for w, vs in groups.items():
        k = W // w
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        for v in vs:
            ap((w, v))
    return out


def _dpw(items, W):
    # DP over capacities; dp[w] = best value with weight exactly <= w.
    dp = [0] * (W + 1)
    for wi, vi in items:
        if vi == 0 or wi > W:
            continue
        d = dp
        for w in range(W, wi - 1, -1):
            nv = d[w - wi] + vi
            if nv > d[w]:
                d[w] = nv
    return dp[W]


def _dpv(items, W, V):
    # DP over values; dp[v] = least weight achieving value v.
    INF = 1 << 62
    dp = [INF] * (V + 1)
    dp[0] = 0
    for wi, vi in items:
        if vi == 0 or wi > W:
            continue
        d = dp
        for v in range(V, vi - 1, -1):
            nw = d[v - vi] + wi
            if nw < d[v]:
                d[v] = nw
    for v in range(V, -1, -1):
        if dp[v] <= W:
            return v
    return 0


def _half(items, W):
    # Pareto frontier of one half's subsets, built item by item with the
    # same single-pass merge as _frontier (output stays sorted by weight,
    # values strictly increasing).  At most 2**15 pairs for a half of 15.
    ws = [0]
    vs = [0]
    for wi, vi in items:
        n1 = len(ws)
        ow = []
        ov = []
        best = -1
        i = j = 0
        while i < n1 or (j < n1 and ws[j] + wi <= W):
            if j >= n1 or ws[j] + wi > W:
                w, v = ws[i], vs[i]
                i += 1
            elif i >= n1:
                w, v = ws[j] + wi, vs[j] + vi
                j += 1
            else:
                wo, vo = ws[i], vs[i]
                wsh, vsh = ws[j] + wi, vs[j] + vi
                if wo < wsh:
                    w, v = wo, vo
                    i += 1
                elif wsh < wo:
                    w, v = wsh, vsh
                    j += 1
                else:  # same weight: larger value wins, the other is dominated
                    if vo >= vsh:
                        w, v = wo, vo
                    else:
                        w, v = wsh, vsh
                    i += 1
                    j += 1
            if v > best:
                best = v
                ow.append(w)
                ov.append(v)
        ws, vs = ow, ov
    return ws, vs


def _mitm(items, W):
    # Meet in the middle: Pareto frontier of each half, then a linear
    # two-pointer combine (both frontiers sorted by weight, values strictly
    # increasing, so the best partner for a heavier left half only moves
    # one way).  Exact, 2**(n/2) subsets per half at most.
    h = len(items) // 2
    aw, av = _half(items[:h], W)
    bw, bv = _half(items[h:], W)
    best = 0
    j = len(bw) - 1
    for w, v in zip(aw, av):
        rem = W - w
        while j >= 0 and bw[j] > rem:
            j -= 1
        if j < 0:
            break
        tot = v + bv[j]
        if tot > best:
            best = tot
    return best


def _frontier(items, W, budget, cap, units):
    # Sparse Pareto frontier.  Returns the optimum, or -1 to signal abort
    # (caller then runs the fallback).  `budget` bounds merge steps,
    # `cap` bounds frontier size, `units` is the fallback's cost in
    # DP-iteration units (one unit ~ 45 ns); the run aborts when even an
    # optimistic projection says the frontier would lose to the fallback.
    ws = [0]
    vs = [0]
    steps = 0
    n = len(items)
    done = 0
    thresh = units * 3 // 10
    for wi, vi in items:
        done += 1
        n1 = len(ws)
        ow = []
        ov = []
        best = -1
        i = j = 0
        while i < n1 or (j < n1 and ws[j] + wi <= W):
            steps += 1
            if j >= n1 or ws[j] + wi > W:
                w, v = ws[i], vs[i]
                i += 1
            elif i >= n1:
                w, v = ws[j] + wi, vs[j] + vi
                j += 1
            else:
                wo, vo = ws[i], vs[i]
                wsh, vsh = ws[j] + wi, vs[j] + vi
                if wo < wsh:
                    w, v = wo, vo
                    i += 1
                elif wsh < wo:
                    w, v = wsh, vsh
                    j += 1
                else:  # same weight: larger value wins, the other is dominated
                    if vo >= vsh:
                        w, v = wo, vo
                    else:
                        w, v = wsh, vsh
                    i += 1
                    j += 1
            if v > best:
                best = v
                ow.append(w)
                ov.append(v)
        ws, vs = ow, ov
        if len(ws) > cap or steps > budget:
            return -1
        if done < n and steps + (n - done) * 2 * len(ws) > thresh:
            return -1
    return vs[-1] if vs else 0


def _run_fallback(kind, items, W, V):
    if kind == 0:
        return _dpw(items, W)
    if kind == 1:
        return _dpv(items, W, V)
    return _mitm(items, W)


def solve_case(items, W, tot_w, tot_v):
    # items: usable (weight <= W) items with value > 0.
    n = len(items)
    if n == 0:
        return 0
    if tot_w <= W:
        return tot_v
    if n > 200:
        items = _reduce(items, W)
        n = len(items)
        if n == 0:
            return 0
        V = 0
        for _, v in items:
            V += v
    else:
        V = tot_v
    # Cheapest exact fallback, in DP-iteration units (~45 ns each).
    best_units = None
    best_kind = None
    if W <= 2000000 and n * W <= 4000000:
        best_units, best_kind = n * W, 0
    if V <= 2000000 and n * V <= 4000000:
        u = n * V
        if best_units is None or u < best_units:
            best_units, best_kind = u, 1
    if n <= 30:
        u = (1 << (n // 2 + 1)) * 20
        if best_units is None or u < best_units:
            best_units, best_kind = u, 2
    if best_units is None:
        # No array/MITM fallback applies (outside the stated bounds):
        # the frontier alone is still exact.
        return _frontier(items, W, 1 << 62, 1 << 62, 1 << 62)
    if best_units <= 4096:
        return _run_fallback(best_kind, items, W, V)
    r = _frontier(items, W, max(1024, best_units // 4), 16384, best_units)
    if r >= 0:
        return r
    return _run_fallback(best_kind, items, W, V)


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = sorted(os.listdir(inp))[0]
    stem = os.path.splitext(name)[0]
    with open(inp + "/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    p = 0
    t = nums[0]
    p = 1
    out = []
    ap = out.append
    for _ in range(t):
        n_in = nums[p]
        W = nums[p + 1]
        p += 2
        items = []
        tot_w = 0
        tot_v = 0
        iap = items.append
        for _ in range(n_in):
            w = nums[p]
            v = nums[p + 1]
            p += 2
            if w <= W:
                tot_w += w
                tot_v += v
                if v:
                    iap((w, v))
        ap(str(solve_case(items, W, tot_w, tot_v)))
    os.makedirs(outd, exist_ok=True)
    with open(outd + "/" + stem + ".out", "wb") as f:
        f.write(("\n".join(out) + "\n").encode())


main()
