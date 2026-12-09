# Shortest Path Blitz solver.
#
# Queries are grouped by source, so one Dijkstra run answers every query
# sharing a source, and each run stops as soon as every distinct target it
# owes has been settled. The queue discipline adapts to the test profile,
# which the rules describe in detail:
#
# - Many distinct sources over small graphs: distance storage is reused
#   through a stamp array, avoiding a fresh distance list per source.
# - Tiny integer weights (the ties test uses 0, 1 and 2): a circular
#   bucket queue, since frontier distances span at most the largest edge
#   weight, replaces heap operations with list appends.
# - Otherwise: heap entries are single packed integers, distance shifted
#   above the node id, which compare and move faster than tuples.
#
# All arithmetic stays in exact Python integers because answers can pass
# 2**53. Input is the single file in /input; answers go to the matching
# file in /output. Stdin and stdout are not used by the grader.

import os
from heapq import heappop, heappush

INF = 10 ** 30


def solve() -> None:
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))

    n, m, q = nums[0], nums[1], nums[2]

    adj = [[] for _ in range(n)]
    i = 3
    end = 3 + 3 * m
    while i < end:
        adj[nums[i]].append((nums[i + 1], nums[i + 2]))
        i += 3
    cmax = max(nums[5:end:3], default=0)

    by_source = {}
    for idx in range(q):
        s = nums[i]
        t = nums[i + 1]
        i += 2
        bucket = by_source.get(s)
        if bucket is None:
            by_source[s] = [(t, idx)]
        else:
            bucket.append((t, idx))

    answers = ["-1"] * q

    if len(by_source) > 20:
        # Many sources: reuse distance storage via stamps.
        dist = [0] * n
        stamp = [0] * n
        run_id = 0
        for s, bucket in by_source.items():
            owed = {t for t, _ in bucket if t != s}
            if owed:
                run_id += 1
                dist[s] = 0
                stamp[s] = run_id
                heap = [(0, s)]
                while heap:
                    d, u = heappop(heap)
                    if stamp[u] != run_id or d != dist[u]:
                        continue
                    if u in owed:
                        owed.discard(u)
                        if not owed:
                            break
                    for v, w in adj[u]:
                        nd = d + w
                        if stamp[v] != run_id or nd < dist[v]:
                            stamp[v] = run_id
                            dist[v] = nd
                            heappush(heap, (nd, v))
            for t, idx in bucket:
                if t == s:
                    answers[idx] = "0"
                elif run_id and stamp[t] == run_id:
                    answers[idx] = str(dist[t])
    elif cmax <= 4:
        # Tiny weights: circular bucket queue of width cmax + 1.
        size = cmax + 1
        for s, bucket in by_source.items():
            owed = {t for t, _ in bucket if t != s}
            dist = None
            if owed:
                dist = [INF] * n
                dist[s] = 0
                buckets = [[] for _ in range(size)]
                buckets[0].append(s)
                remaining = 1
                d = 0
                graph = adj
                while remaining and owed:
                    b = buckets[d % size]
                    while b:
                        u = b.pop()
                        remaining -= 1
                        if dist[u] != d:
                            continue
                        if u in owed:
                            owed.discard(u)
                            if not owed:
                                break
                        for v, w in graph[u]:
                            nd = d + w
                            if nd < dist[v]:
                                dist[v] = nd
                                buckets[nd % size].append(v)
                                remaining += 1
                    d += 1
            for t, idx in bucket:
                if t == s:
                    answers[idx] = "0"
                elif dist is not None and dist[t] != INF:
                    answers[idx] = str(dist[t])
    else:
        # General case: packed-integer heap entries.
        shift = max(1, (n - 1).bit_length())
        mask = (1 << shift) - 1
        for s, bucket in by_source.items():
            owed = {t for t, _ in bucket if t != s}
            dist = None
            if owed:
                dist = [INF] * n
                dist[s] = 0
                heap = [s]
                while heap:
                    key = heappop(heap)
                    d = key >> shift
                    u = key & mask
                    if d != dist[u]:
                        continue
                    if u in owed:
                        owed.discard(u)
                        if not owed:
                            break
                    for v, w in adj[u]:
                        nd = d + w
                        if nd < dist[v]:
                            dist[v] = nd
                            heappush(heap, (nd << shift) | v)
            for t, idx in bucket:
                if t == s:
                    answers[idx] = "0"
                elif dist is not None and dist[t] != INF:
                    answers[idx] = str(dist[t])

    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    solve()
