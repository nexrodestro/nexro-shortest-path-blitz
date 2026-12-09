# Shortest Path Blitz solver

Entry for make.fun `u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6`:
exact single-source shortest paths on large sparse directed graphs with
non-negative integer weights (0..1e12), least CPU time wins.

`main.py` (Python 3.13, standard library only) reads the case from the only
file in `/input` and writes one answer per query to `/output/<id>.out`
(stdin/stdout fallback for local runs).

Method: queries grouped by source (one Dijkstra per distinct source, not per
query; repeated pairs deduplicated when Q > 20000), each search stopping once
all targets asked from that source are settled. The priority queue adapts:
Dial circular buckets for small weights (many-ties regime), packed integer
heap keys over packed edges for few sources, tuple keys for sparse
chain-like graphs (distances ~1e16) and for many-source cases, where
generation-stamped target marks plus a touched-list distance reset avoid
O(N) setup per source. Exact integer arithmetic throughout.

Verified against the kit examples and fuzzed against a Bellman-Ford oracle
(4000 small graphs across weight regimes, plus a 25000-query dedupe case).
