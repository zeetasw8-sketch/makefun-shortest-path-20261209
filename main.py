# Shortest Path Blitz solver.
#
# Strategy, shaped by the hidden-test profile in the rules: most tests ask
# many queries from only a handful of distinct sources, so queries are
# grouped by source and one Dijkstra run answers every query sharing that
# source. Each run stops as soon as every distinct target it owes has been
# settled, which keeps small-graph and repeated-pair tests cheap. Distance
# storage is reused across runs through a stamp array instead of clearing a
# fresh list per source, and all arithmetic stays in exact Python integers
# because answers can pass 2**53.
#
# Input arrives as the single file in /input and answers go to the matching
# file in /output; stdin and stdout are not used by the grader.

import os
from heapq import heappop, heappush


def solve() -> None:
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))

    n, m, q = nums[0], nums[1], nums[2]

    # Adjacency as lists of (neighbour, weight) pairs; tuple unpacking in
    # the relaxation loop is faster than parallel arrays in CPython.
    adj = [[] for _ in range(n)]
    i = 3
    end = 3 + 3 * m
    while i < end:
        adj[nums[i]].append((nums[i + 1], nums[i + 2]))
        i += 3

    # Group query indices by source so each distinct source costs one run.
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
    dist = [0] * n
    stamp = [0] * n
    run_id = 0

    for s, bucket in by_source.items():
        # Distinct targets still owed; the run ends when this empties.
        owed = set()
        for t, _ in bucket:
            if t != s:
                owed.add(t)
        if owed:
            run_id += 1
            dist[s] = 0
            stamp[s] = run_id
            heap = [(0, s)]
            push = heappush
            pop = heappop
            discard = owed.discard
            graph = adj
            while heap:
                d, u = pop(heap)
                if stamp[u] != run_id or d != dist[u]:
                    continue
                if u in owed:
                    discard(u)
                    if not owed:
                        break
                for v, w in graph[u]:
                    nd = d + w
                    if stamp[v] != run_id or nd < dist[v]:
                        stamp[v] = run_id
                        dist[v] = nd
                        push(heap, (nd, v))
        for t, idx in bucket:
            if t == s:
                answers[idx] = "0"
            elif stamp[t] == run_id and run_id:
                answers[idx] = str(dist[t])
            # Unreached targets keep the default "-1". A target stamped by
            # an earlier run cannot occur here: stamp only equals run_id
            # when this run reached it, and run_id is 0 only when every
            # query from this source was s == t.

    os.makedirs("/output", exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    solve()
