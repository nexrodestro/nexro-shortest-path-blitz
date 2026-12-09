"""Shortest Path Blitz solver.

One Dijkstra search per distinct query source (queries grouped by source,
repeated pairs deduplicated when Q is large), stopping as soon as every
target asked from that source is settled. The priority queue adapts to the
weight range and graph shape, picked by local benchmarks over regimes
mirroring the hidden tests (random sparse, long chain, fan-out, repeated
pairs, many ties, road grid, many small sources, no edges):

- small weights (max <= 256, not a sparse chain): Dial circular buckets,
  which crush the many-ties regime where a heap drowns in equal keys;
- few sources on a non-sparse graph: packed integer heap keys
  (distance << 15 | node) over packed edges (node << 40 | weight);
- sparse chain-like graph: tuple adjacency + tuple heap keys (distances
  reach ~1e16 there, so packed-key shifts cost more than tuples);
- many sources: tuple heap keys, generation-stamped target marks and a
  touched-list distance reset, so a search over a small component never
  pays O(N) setup. Few sources instead get a fresh distance list and a
  bytearray target mark, both C-speed to allocate.

Input is the only file in /input, answers go to /output/<id>.out, with a
stdin/stdout fallback for local runs. Nodes are 0..N-1, weights fit in
40 bits (<= 1e12), exact integer arithmetic throughout.
"""

from heapq import heappush, heappop
from os import listdir
import sys

MASK40 = (1 << 40) - 1
INF = 1 << 62


def solve(data):
    nums = list(map(int, data.split()))
    n, m, q = nums[0], nums[1], nums[2]
    eend = 3 + 3 * m
    wmax = max(nums[5:eend:3]) if m else 0

    # Group queries by source; with very many queries the pairs repeat,
    # so deduplicate and copy answers to the repeats at the end.
    groups = {}
    dups = []
    qi = 0
    if q > 20000:
        seen = {}
        for s, t in zip(nums[eend::2], nums[eend + 1::2]):
            key = (s << 15) | t
            first = seen.get(key)
            if first is None:
                seen[key] = qi
                g = groups.get(s)
                if g is None:
                    groups[s] = [(t, qi)]
                else:
                    g.append((t, qi))
            else:
                dups.append((qi, first))
            qi += 1
    else:
        for s, t in zip(nums[eend::2], nums[eend + 1::2]):
            g = groups.get(s)
            if g is None:
                groups[s] = [(t, qi)]
            else:
                g.append((t, qi))
            qi += 1

    dial = wmax <= 256 and m * 2 >= n * 3
    lowdeg = m * 10 < n * 13
    adj = [[] for _ in range(n)]
    if lowdeg and not dial:
        for u, v, w in zip(nums[3:eend:3], nums[4:eend:3], nums[5:eend:3]):
            adj[u].append((v, w))
    else:
        for u, v, w in zip(nums[3:eend:3], nums[4:eend:3], nums[5:eend:3]):
            adj[u].append((v << 40) | w)

    ans = [0] * q
    push, pop = heappush, heappop
    packed_heap = len(groups) <= 16 and not lowdeg
    many = len(groups) > 16
    dist = [INF] * n
    stamp = [0] * n
    gen = 0
    mark = None
    for s, qs in groups.items():
        if many:
            gen += 1
            rem = 0
            for t, _ in qs:
                if stamp[t] != gen:
                    stamp[t] = gen
                    if t != s:
                        rem += 1
            touched = [s]
        else:
            mark = bytearray(n)
            rem = 0
            for t, _ in qs:
                if not mark[t]:
                    mark[t] = 1
                    if t != s:
                        rem += 1
            dist = [INF] * n
            touched = None
        dist[s] = 0
        if rem and dial:
            size = wmax + 1
            buckets = [[] for _ in range(size)]
            buckets[0].append(s)
            cur = 0
            cur_idx = 0
            pending = 1
            while pending and rem:
                b = buckets[cur_idx]
                while b:
                    u = b.pop()
                    pending -= 1
                    if dist[u] != cur:
                        continue
                    if u != s and (stamp[u] == gen if many else mark[u]):
                        rem -= 1
                        if not rem:
                            break
                    for p in adj[u]:
                        v = p >> 40
                        w = p & MASK40
                        nd = cur + w
                        if nd < dist[v]:
                            if many and dist[v] == INF:
                                touched.append(v)
                            dist[v] = nd
                            idx = cur_idx + w
                            if idx >= size:
                                idx -= size
                            buckets[idx].append(v)
                            pending += 1
                cur += 1
                cur_idx += 1
                if cur_idx == size:
                    cur_idx = 0
        elif rem and lowdeg:
            heap = [(0, s)]
            while heap and rem:
                d, u = pop(heap)
                if d != dist[u]:
                    continue
                if u != s and (stamp[u] == gen if many else mark[u]):
                    rem -= 1
                    if not rem:
                        break
                for v, w in adj[u]:
                    nd = d + w
                    if nd < dist[v]:
                        if many and dist[v] == INF:
                            touched.append(v)
                        dist[v] = nd
                        push(heap, (nd, v))
        elif rem and packed_heap:
            heap = [s]
            while heap and rem:
                key = pop(heap)
                u = key & 32767
                d = key >> 15
                if d != dist[u]:
                    continue
                if u != s and (stamp[u] == gen if many else mark[u]):
                    rem -= 1
                    if not rem:
                        break
                for p in adj[u]:
                    v = p >> 40
                    nd = d + (p & MASK40)
                    if nd < dist[v]:
                        if many and dist[v] == INF:
                            touched.append(v)
                        dist[v] = nd
                        push(heap, (nd << 15) | v)
        elif rem:
            heap = [(0, s)]
            while heap and rem:
                d, u = pop(heap)
                if d != dist[u]:
                    continue
                if u != s and (stamp[u] == gen if many else mark[u]):
                    rem -= 1
                    if not rem:
                        break
                for p in adj[u]:
                    v = p >> 40
                    nd = d + (p & MASK40)
                    if nd < dist[v]:
                        if many and dist[v] == INF:
                            touched.append(v)
                        dist[v] = nd
                        push(heap, (nd, v))
        for t, qi2 in qs:
            d = dist[t]
            ans[qi2] = d if d < INF else -1
        if many:
            for v in touched:
                dist[v] = INF
    for qi2, first in dups:
        ans[qi2] = ans[first]
    return ("\n".join(map(str, ans)) + "\n").encode() if q else b""


def main():
    try:
        names = listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        out = solve(data)
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
