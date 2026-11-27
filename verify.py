#!/usr/bin/env python3
"""
Standalone, zero-dependency exact verifier for the counterexample family G_{k,m}
disproving the strong 2-kernel half-bound question of Nguyen, Scott, and Seymour
(arXiv:2409.05039, Electronic Journal of Combinatorics 33(1), 2026, #P1.32).

For each (k, m), constructs G_{k,m} and independently verifies:
  1. Simple oriented graph (no loops, no parallel arcs, no directed 2-cycles).
  2. No sources (every vertex has in-degree >= 1).
  3. (S, T) is a valid split and the UNIQUE split of G_{k,m}.
  4. {v, d} is a valid ordinary 2-kernel of size 2.
  5. Exact minimum strong 2-kernel size equals (2k + 1)m + 1 (by exhaustive case
     analysis over K cap T and forced vertices in S).
  6. Optional cross-check via SciPy MILP if scipy/numpy are installed.
"""

from __future__ import annotations
import sys
from typing import Dict, List, Optional, Set, Tuple


def build_G(k: int, m: int) -> Tuple[int, List[int], List[int], List[Set[int]], List[Set[int]], Dict[str, object]]:
    """Construct the split digraph G_{k,m}."""
    if k < 1 or m < 1:
        raise ValueError("k and m must be positive integers")
    r = 2 * k + 1
    q_cnt = (k + 1) * m

    p0, p1, b = 0, 1, 2
    T_cyc = list(range(3, 3 + r))
    T = [p0, p1, b] + T_cyc

    v = 3 + r
    d = 4 + r
    Q = list(range(5 + r, 5 + r + q_cnt))
    cur = 5 + r + q_cnt
    S_groups: List[List[int]] = []
    for _ in range(r):
        S_groups.append(list(range(cur, cur + m)))
        cur += m
    n = cur
    S = list(range(3 + r, n))

    out_adj: List[Set[int]] = [set() for _ in range(n)]
    in_adj: List[Set[int]] = [set() for _ in range(n)]

    def add(x: int, y: int) -> None:
        if x == y:
            raise AssertionError(f"Self-loop at {x}")
        if y in out_adj[x] or x in out_adj[y]:
            raise AssertionError(f"Duplicate arc or 2-cycle between {x} and {y}")
        out_adj[x].add(y)
        in_adj[y].add(x)

    # Tournament arcs on T
    add(p0, p1)
    add(p0, b)
    add(p1, b)
    for i in range(r):
        add(T_cyc[i], p0)
        add(T_cyc[i], p1)
        add(b, T_cyc[i])
        for step in range(1, k + 1):
            add(T_cyc[i], T_cyc[(i + step) % r])

    # Arcs between S and T
    add(p0, v)
    add(v, b)
    for i in range(r):
        add(v, T_cyc[i])
    add(p1, d)
    for q in Q:
        add(b, q)
    for i in range(r):
        for s in S_groups[i]:
            add(T_cyc[i], s)

    meta = {"p0": p0, "p1": p1, "b": b, "T_cyc": T_cyc, "v": v, "d": d, "Q": Q, "S_groups": S_groups}
    return n, S, T, out_adj, in_adj, meta


def compute_reach(n: int, out_adj: List[Set[int]]) -> Tuple[List[Set[int]], List[Set[int]]]:
    r1 = [{u} | out_adj[u] for u in range(n)]
    r2: List[Set[int]] = []
    for u in range(n):
        s = set(r1[u])
        for w in out_adj[u]:
            s |= out_adj[w]
        r2.append(s)
    return r1, r2


def check_oriented_no_sources_unique_split(
    n: int, S: List[int], T: List[int], out_adj: List[Set[int]], in_adj: List[Set[int]]
) -> None:
    S_set, T_set = set(S), set(T)
    assert S_set.isdisjoint(T_set) and len(S_set) + len(T_set) == n

    # Oriented graph & consistency of out_adj / in_adj
    for u in range(n):
        assert u not in out_adj[u], f"Loop at {u}"
        for w in out_adj[u]:
            assert u in in_adj[w], f"Inconsistent in_adj for {u}->{w}"
            assert u not in out_adj[w], f"2-cycle between {u} and {w}"
        for w in in_adj[u]:
            assert u in out_adj[w], f"Inconsistent out_adj for {w}->{u}"

    # No sources
    for u in range(n):
        assert len(in_adj[u]) >= 1, f"Vertex {u} is a source"

    # Valid split: S stable, G[T] tournament
    undir = [out_adj[u] | in_adj[u] for u in range(n)]
    for s in S:
        assert not (undir[s] & S_set), f"Arc inside S incident to {s}"
    for t in T:
        assert (undir[t] & T_set) == T_set - {t}, f"T is not a tournament at {t}"

    # Unique split: no 1-vertex move or 1-for-1 swap produces another split
    for s in S:
        assert len(undir[s] & T_set) < len(T), f"Alternative split by moving {s} to T"
    for t in T:
        assert len(undir[t] & S_set) > 0, f"Alternative split by moving {t} to S"
    for t in T:
        for s in S:
            can_swap = (
                len(undir[s] & (T_set - {t})) == len(T) - 1
                and len(undir[t] & (S_set - {s})) == 0
            )
            assert not can_swap, f"Alternative split by swapping {t} and {s}"


def is_2kernel(n: int, out_adj: List[Set[int]], r2: List[Set[int]], K: Set[int]) -> bool:
    for u in K:
        for w in K:
            if w in out_adj[u]:
                return False
    covered = set()
    for u in K:
        covered |= r2[u]
    return len(covered) == n


def is_strong_2kernel(
    n: int, S: List[int], T: List[int], out_adj: List[Set[int]], r1: List[Set[int]], r2: List[Set[int]], K: Set[int]
) -> bool:
    if not is_2kernel(n, out_adj, r2, K):
        return False
    KT = K & set(T)
    for t in T:
        cov1 = any(t in r1[x] for x in K)
        cov2_T = any(t in r2[x] for x in KT)
        if not (cov1 or cov2_T):
            return False
    return True


def exact_min_strong_2kernel(
    n: int, S: List[int], T: List[int], out_adj: List[Set[int]], in_adj: List[Set[int]]
) -> Tuple[int, Set[int]]:
    r"""
    Exact minimum strong 2-kernel size via exhaustive case analysis on K cap T.
    Since K is stable and T is a tournament, |K cap T| <= 1. For each choice
    tc in {None} U T, every s in S that is neither 2-covered by tc nor 2-covered
    by any s' in (S \ N(tc)) \ {s} is forced into K (or invalidates tc if s in N(tc)).
    For G_{k,m}, the forced set is itself a valid strong 2-kernel in every feasible case,
    certifying the exact minimum with zero external solver dependencies.
    """
    r1, r2 = compute_reach(n, out_adj)
    T_set = set(T)
    best_size = n + 1
    best_K: Set[int] = set()

    for tc in [None] + T:
        if tc is None:
            U = set(S)
            covT: Set[int] = set()
            for s in U:
                covT |= r1[s] & T_set
        else:
            adj_t = out_adj[tc] | in_adj[tc]
            U = {s for s in S if s not in adj_t}
            covT = set(r2[tc] & T_set)
            for s in U:
                covT |= r1[s] & T_set
        if covT != T_set:
            continue

        forced: Set[int] = set()
        feasible = True
        for s in S:
            cov_t = tc is not None and s in r2[tc]
            cov_other = any(sp != s and s in r2[sp] for sp in U)
            if not cov_t and not cov_other:
                if s not in U:
                    feasible = False
                    break
                forced.add(s)
        if not feasible:
            continue

        K_cand = ({tc} if tc is not None else set()) | forced
        # Verify K_cand is already a valid strong 2-kernel (making |K_cand| exact for this tc)
        assert is_strong_2kernel(n, S, T, out_adj, r1, r2, K_cand), (
            f"Forced set for tc={tc} did not complete a strong 2-kernel"
        )
        if len(K_cand) < best_size:
            best_size = len(K_cand)
            best_K = K_cand

    assert best_size <= n, "No strong 2-kernel found!"
    return best_size, best_K


def milp_crosscheck(n: int, S: List[int], T: List[int], out_adj: List[Set[int]]) -> Optional[Tuple[int, int]]:
    """Optional independent SciPy MILP cross-check for (min_strong, min_std)."""
    try:
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
    except ImportError:
        return None

    adj = np.zeros((n, n), dtype=int)
    for u in range(n):
        for w in out_adj[u]:
            adj[u, w] = 1
    undir = adj + adj.T
    R1 = ((np.eye(n, dtype=int) + adj) > 0).astype(int)
    R2 = ((np.eye(n, dtype=int) + adj + adj @ adj) > 0).astype(int)

    stab_rows = []
    for u in range(n):
        for w in range(u + 1, n):
            if undir[u, w]:
                row = np.zeros(n)
                row[u] = row[w] = 1.0
                stab_rows.append(row)

    # Strong 2-kernel MILP
    rows = list(stab_rows)
    lbs = [-np.inf] * len(stab_rows)
    ubs = [1.0] * len(stab_rows)
    for s in S:
        rows.append(R2[:, s].astype(float))
        lbs.append(1.0)
        ubs.append(np.inf)
    for t in T:
        row = np.zeros(n)
        for u in S:
            if R1[u, t]:
                row[u] = 1.0
        for u in T:
            if R2[u, t]:
                row[u] = 1.0
        rows.append(row)
        lbs.append(1.0)
        ubs.append(np.inf)
    res_strong = milp(
        c=np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(rows), lbs, ubs),
    )
    assert res_strong.success

    # Ordinary 2-kernel MILP
    rows_std = list(stab_rows) + [R2[:, u].astype(float) for u in range(n)]
    lbs_std = [-np.inf] * len(stab_rows) + [1.0] * n
    ubs_std = [1.0] * len(stab_rows) + [np.inf] * n
    res_std = milp(
        c=np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(rows_std), lbs_std, ubs_std),
    )
    assert res_std.success
    return int(round(res_strong.fun)), int(round(res_std.fun))


def main() -> int:
    instances = [(1, 7), (1, 8), (2, 5), (5, 10), (10, 10), (20, 10)]
    print("Verifying counterexamples G_{k,m} to Nguyen-Scott-Seymour (EJC 33(1), 2026, #P1.32):")
    for k, m in instances:
        n, S, T, out_adj, in_adj, meta = build_G(k, m)
        check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)
        r1, r2 = compute_reach(n, out_adj)
        K_std = {meta["v"], meta["d"]}
        assert is_2kernel(n, out_adj, r2, K_std)
        assert not is_strong_2kernel(n, S, T, out_adj, r1, r2, K_std)

        min_strong, _ = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
        expected = (2 * k + 1) * m + 1
        assert min_strong == expected, f"Mismatch: {min_strong} != {expected}"
        assert min_strong > n / 2, f"Not a counterexample: {min_strong} <= {n/2}"

        milp_note = ""
        if n <= 60:
            mc = milp_crosscheck(n, S, T, out_adj)
            if mc is not None:
                assert mc[0] == min_strong and mc[1] == 2
                milp_note = f" [MILP cross-checked: strong={mc[0]}, std={mc[1]}]"

        print(
            f"  G({k:2d}, {m:2d}): |V|={n:4d} (|T|={len(T):2d}, |S|={len(S):4d}), "
            f"|V|/2={n/2:6.1f}, min_strong={min_strong:4d} ({min_strong/n:.4f}), "
            f"std=2{milp_note}"
        )
    print("All counterexamples verified successfully.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
