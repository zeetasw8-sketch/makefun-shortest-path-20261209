# Shortest Path Blitz solver v6.
#
# Queries grouped by source; identical queries deduplicated when they
# dominate. Parse via the C JSON scanner (input is single-space/LF),
# falling back to map(int, split()) on any irregularity. Dispatch by
# profile: bidirectional Dijkstra for few targets per source, DAG DP
# when every edge runs one way, SPFA with a pop budget for sparse
# large-weight graphs, Dial bucket for small weights, packed-integer
# heap otherwise, stamp-reuse Dijkstra for many sources. Exact integer
# arithmetic throughout (answers can pass 2**53).
import os
from heapq import heappop, heappush
from collections import deque
from operator import sub, lt, gt
INF = 10 ** 30
_TR = bytes.maketrans(b" \t\r\n", b",,,,")
try:
    from _json import make_scanner as _make_scanner
    class _Ctx:
        object_hook = None; parse_int = int; parse_float = int
        parse_constant = int; strict = True; object_pairs_hook = None
        memo = {}
    _scan = _make_scanner(_Ctx())
except Exception:
    _scan = None

def _parse(data):
    if _scan is not None:
        try:
            return _scan((b"[" + data.translate(_TR).strip(b",") + b"]").decode(), 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))

def solve_bytes(data):
    nums = _parse(data)
    n, m, q = nums[0], nums[1], nums[2]
    end = 3 + 3 * m
    us = nums[3:end:3]; vs = nums[4:end:3]; ws = nums[5:end:3]
    ss = nums[end::2]; ts = nums[end + 1::2]
    if m == 0:
        return ["0" if s == t else "-1" for s, t in zip(ss, ts)]
    cmax = max(ws)
    shift = max(1, (n - 1).bit_length()); mask = (1 << shift) - 1
    dedupe = q > 2 * m and q > 1000
    pairs = list(set(zip(ss, ts))) if dedupe else None

    def bidir(pairs_list):
        adj = [[] for _ in range(n)]; radj = [[] for _ in range(n)]
        it = iter(nums[3:end])
        for u, v, w in zip(it, it, it):
            adj[u].append((w << shift) | v); radj[v].append((w << shift) | u)
        dF = [0] * n; stF = [0] * n; dB = [0] * n; stB = [0] * n; run = 0
        mk = mask; sh = shift; out = []
        append = out.append
        for s, t in pairs_list:
            if t == s:
                append("0"); continue
            run += 1
            dF[s] = 0; stF[s] = run; dB[t] = 0; stB[t] = run
            hF = [s]; hB = [t]; mu = INF
            while hF and hB:
                if hF[0] <= hB[0]:
                    x = heappop(hF); u = x & mk; d = x >> sh
                    if stF[u] != run or d != dF[u]:
                        continue
                    if d + (hB[0] >> sh) >= mu:
                        break
                    if stB[u] == run and d + dB[u] < mu:
                        mu = d + dB[u]
                    for e in adj[u]:
                        v = e & mk; nd = d + (e >> sh)
                        if stF[v] != run or nd < dF[v]:
                            stF[v] = run; dF[v] = nd
                            heappush(hF, (nd << sh) | v)
                            if stB[v] == run and nd + dB[v] < mu:
                                mu = nd + dB[v]
                else:
                    x = heappop(hB); u = x & mk; d = x >> sh
                    if stB[u] != run or d != dB[u]:
                        continue
                    if d + (hF[0] >> sh) >= mu:
                        break
                    if stF[u] == run and d + dF[u] < mu:
                        mu = d + dF[u]
                    for e in radj[u]:
                        v = e & mk; nd = d + (e >> sh)
                        if stB[v] != run or nd < dB[v]:
                            stB[v] = run; dB[v] = nd
                            heappush(hB, (nd << sh) | v)
                            if stF[v] == run and nd + dF[v] < mu:
                                mu = nd + dF[v]
            append(str(mu) if mu != INF else "-1")
        return out

    if dedupe:
        srcs = {s for s, _ in pairs}
        if cmax > 4 and n >= 2000 and len(pairs) <= 2 * len(srcs):
            cache = dict(zip(pairs, bidir(pairs)))
            return list(map(cache.__getitem__, zip(ss, ts)))
        oss, ots = ss, ts
        ss = [s for s, _ in pairs]; ts = [t for _, t in pairs]
        q = len(pairs)

    sources = set(ss)
    if not dedupe and cmax > 4 and n >= 2000 and q <= 2 * len(sources):
        return bidir(list(zip(ss, ts)))

    if len(sources) <= 20 and cmax > 256:
        sample = sorted(ws[::max(1, m // 512)])
        if sample[len(sample) // 2] > 2048:
            dists = {}
            step = max(1, m // 512)
            sus = us[::step]; svs = vs[::step]
            dag = 0
            fwd_samp = sum(map(lt, sus, svs))
            if fwd_samp == len(sus):
                if max(map(sub, us, vs)) < 0:
                    dag = 1
            elif fwd_samp == 0 and sum(map(gt, sus, svs)) == len(sus):
                if min(map(sub, us, vs)) > 0:
                    dag = -1
            if not dag and (fwd_samp > 0.8 * len(sus)
                            or fwd_samp < 0.2 * len(sus) or m > 2 * n):
                pass
            else:
                adj = [[] for _ in range(n)]
                [adj[u].append((v, w)) for u, v, w in zip(us, vs, ws)]
                if dag:
                    for s in sources:
                        dist = [INF] * n; dist[s] = 0
                        rng = range(s, n) if dag > 0 else range(s, -1, -1)
                        for u in rng:
                            d = dist[u]
                            if d != INF:
                                for v, w in adj[u]:
                                    nd = d + w
                                    if nd < dist[v]:
                                        dist[v] = nd
                        dists[s] = dist
                budget = 3 * n // 2 + 1000
                slf = m * 10 >= 19 * n
                for s in sources if not dag else ():
                    dist = [INF] * n; dist[s] = 0
                    inq = bytearray(n); inq[s] = 1
                    dq = deque([s]); pops = 0
                    while dq:
                        u = dq.popleft(); inq[u] = 0; d = dist[u]; pops += 1
                        if pops > budget:
                            break
                        for v, w in adj[u]:
                            nd = d + w
                            if nd < dist[v]:
                                dist[v] = nd
                                if not inq[v]:
                                    inq[v] = 1
                                    if slf and dq and nd < dist[dq[0]]:
                                        dq.appendleft(v)
                                    else:
                                        dq.append(v)
                    else:
                        dists[s] = dist
                        continue
                    ow = {t for a, t in zip(ss, ts) if a == s and t != s}
                    dist = [INF] * n; dist[s] = 0; heap = [(0, s)]
                    settled = bytearray(n)
                    while heap and ow:
                        d, u = heappop(heap)
                        if settled[u]:
                            continue
                        settled[u] = 1
                        if u in ow:
                            ow.discard(u)
                            if not ow:
                                break
                        for v, w in adj[u]:
                            nd = d + w
                            if nd < dist[v]:
                                dist[v] = nd; heappush(heap, (nd, v))
                    dists[s] = dist
                if dedupe:
                    cache = {}
                    for s, t in pairs:
                        d = dists[s][t]
                        cache[(s, t)] = str(d) if d != INF else "-1"
                    return list(map(cache.__getitem__, zip(oss, ots)))
                return [str(d[t]) if (d := dists[s])[t] != INF else "-1"
                        for s, t in zip(ss, ts)]

    by = {}
    for idx, (s, t) in enumerate(zip(ss, ts)):
        b = by.get(s)
        if b is None:
            by[s] = [(t, idx)]
        else:
            b.append((t, idx))
    answers = ["-1"] * q
    many = len(by) > 20

    def put(bucket, s, dist, stamp=None, run=0):
        for t, idx in bucket:
            if t == s:
                answers[idx] = "0"
            elif stamp is not None:
                if stamp[t] == run:
                    answers[idx] = str(dist[t])
            elif dist[t] != INF:
                answers[idx] = str(dist[t])

    if cmax <= 256 and not many:
        adj = [[] for _ in range(n)]
        [adj[u].append((v, w)) for u, v, w in zip(us, vs, ws)]
        size = cmax + 1
        for s, bucket in by.items():
            ow = {t for t, _ in bucket if t != s}
            if not ow:
                put(bucket, s, [INF] * n)
                continue
            dist = [INF] * n; dist[s] = 0
            buckets = [[] for _ in range(size)]; buckets[0].append(s)
            remaining = 1; d = 0
            while remaining and ow:
                b = buckets[d % size]
                while b:
                    u = b.pop(); remaining -= 1
                    if dist[u] != d:
                        continue
                    if u in ow:
                        ow.discard(u)
                        if not ow:
                            break
                    for v, w in adj[u]:
                        nd = d + w
                        if nd < dist[v]:
                            dist[v] = nd
                            buckets[nd % size].append(v); remaining += 1
                d += 1
            put(bucket, s, dist)
    elif not many:
        adj = [[] for _ in range(n)]
        it = iter(nums[3:end])
        for u, v, w in zip(it, it, it):
            adj[u].append((w << shift) | v)
        mk = mask; sh = shift
        for s, bucket in by.items():
            ow = {t for t, _ in bucket if t != s}
            if not ow:
                put(bucket, s, [INF] * n)
                continue
            dist = [INF] * n; dist[s] = 0
            heap = [s]
            if len(ow) * 4 < n:
                while heap:
                    x = heappop(heap); u = x & mk; d = x >> sh
                    if d != dist[u]:
                        continue
                    if u in ow:
                        ow.discard(u)
                        if not ow:
                            break
                    for e in adj[u]:
                        v = e & mk; nd = d + (e >> sh)
                        if nd < dist[v]:
                            dist[v] = nd; heappush(heap, (nd << sh) | v)
            else:
                while heap:
                    x = heappop(heap); u = x & mk; d = x >> sh
                    if d != dist[u]:
                        continue
                    for e in adj[u]:
                        v = e & mk; nd = d + (e >> sh)
                        if nd < dist[v]:
                            dist[v] = nd; heappush(heap, (nd << sh) | v)
            put(bucket, s, dist)
    else:
        adj = [[] for _ in range(n)]
        [adj[u].append((v, w)) for u, v, w in zip(us, vs, ws)]
        dist = [0] * n; stamp = [0] * n; run = 0
        for s, bucket in by.items():
            ow = {t for t, _ in bucket if t != s}
            if not ow:
                put(bucket, s, dist, stamp, run)
                continue
            run += 1; dist[s] = 0; stamp[s] = run
            if cmax <= 256:
                size = cmax + 1
                buckets = [[] for _ in range(size)]; buckets[0].append(s)
                remaining = 1; d = 0
                while remaining and ow:
                    b = buckets[d % size]
                    while b:
                        u = b.pop(); remaining -= 1
                        if stamp[u] != run or dist[u] != d:
                            continue
                        if u in ow:
                            ow.discard(u)
                            if not ow:
                                break
                        for v, w in adj[u]:
                            nd = d + w
                            if stamp[v] != run or nd < dist[v]:
                                stamp[v] = run; dist[v] = nd
                                buckets[nd % size].append(v); remaining += 1
                    d += 1
            else:
                heap = [(0, s)]
                while heap:
                    d, u = heappop(heap)
                    if stamp[u] != run or d != dist[u]:
                        continue
                    if u in ow:
                        ow.discard(u)
                        if not ow:
                            break
                    for v, w in adj[u]:
                        nd = d + w
                        if stamp[v] != run or nd < dist[v]:
                            stamp[v] = run; dist[v] = nd
                            heappush(heap, (nd, v))
            put(bucket, s, dist, stamp, run)

    if dedupe:
        cache = dict(zip(pairs, answers))
        return list(map(cache.__getitem__, zip(oss, ots)))
    return answers

def solve():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    answers = solve_bytes(data)
    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers)); fh.write("\n")

if __name__ == "__main__":
    solve()
