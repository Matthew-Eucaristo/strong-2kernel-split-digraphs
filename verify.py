#!/usr/bin/env python3
"""
Standalone, zero-dependency exact verifier for the family G_{k,m} resolving
an open question from Section 2 of Nguyen, Scott, and Seymour
("Distant digraph domination", Electronic Journal of Combinatorics 33(1), 2026,
#P1.32; arXiv:2409.05039).

For each (k, m), constructs G_{k,m} and independently verifies:
  1. Simple oriented graph (no loops, no parallel arcs, no directed 2-cycles).
  2. No sources (every vertex has in-degree >= 1).
  3. (S, T) is a valid split and the UNIQUE split of G_{k,m}.
  4. {v, d} is a valid ordinary 2-kernel of size 2.
  5. Exact minimum strong 2-kernel size equals (2k + 1)m + 1, verified by:
     (a) structural case analysis over K cap T (`exact_min_strong_2kernel`),
     (b) a general-purpose, definition-only pure-Python branch-and-bound solver
         over independent sets (`exact_min_2kernel_general`) with zero knowledge
         of the structure of G_{k,m}, and
     (c) an optional SciPy MILP cross-check (explicitly reported as PASSED or
         SKIPPED when SciPy is unavailable).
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


def exact_min_2kernel_general(
    n: int,
    S: List[int],
    T: List[int],
    out_adj: List[Set[int]],
    strong: bool = True,
) -> Optional[Tuple[int, Set[int]]]:
    """
    General-purpose, definition-only exact solver for minimum (strong or ordinary)
    2-kernels in an arbitrary split digraph using pure-Python branch-and-bound
    over independent sets.

    Uses only the definitions of split digraph, independent set, 2-kernel, and
    strong 2-kernel, with no knowledge of the structure of G_{k,m}.
    Returns (min_size, best_K), or None if no valid kernel exists.
    """
    if n == 0:
        return 0, set()

    r1, r2 = compute_reach(n, out_adj)
    S_set = set(S)
    T_set = set(T)
    S_mask = 0
    for s in S_set:
        S_mask |= 1 << s
    T_mask = 0
    for t in T_set:
        T_mask |= 1 << t

    # Closed undirected neighborhood bitmask for independence constraint
    closed_adj = [1 << u for u in range(n)]
    for u in range(n):
        for w in out_adj[u]:
            closed_adj[u] |= 1 << w
            closed_adj[w] |= 1 << u

    # Definition-only coverage bitmask for each vertex x
    covers_mask = [0] * n
    for x in range(n):
        r1_m = 0
        for u in r1[x]:
            r1_m |= 1 << u
        r2_m = 0
        for u in r2[x]:
            r2_m |= 1 << u
        if not strong:
            covers_mask[x] = r2_m
        elif x in T_set:
            # x in T 2-covers both S and T
            covers_mask[x] = r2_m
        else:
            # x in S 2-covers S and 1-covers T
            covers_mask[x] = (r2_m & S_mask) | (r1_m & T_mask)

    # For each vertex u, bitmask of vertices x that validly cover u
    coverers_mask = [0] * n
    for x in range(n):
        cm = covers_mask[x]
        while cm:
            lsb = cm & -cm
            u = lsb.bit_length() - 1
            coverers_mask[u] |= 1 << x
            cm ^= lsb

    all_mask = (1 << n) - 1
    best_size = n + 1
    best_mask = 0

    def search(chosen_mask: int, chosen_size: int, avail_mask: int, uncovered_mask: int) -> None:
        nonlocal best_size, best_mask

        # Iterative unit propagation: any uncovered vertex with 0 available
        # coverers prunes the branch; any with 1 available coverer forces it.
        while uncovered_mask:
            if chosen_size >= best_size:
                return

            best_u = -1
            best_opts = 0
            best_deg = n + 1

            um = uncovered_mask
            while um:
                lsb = um & -um
                u = lsb.bit_length() - 1
                opts = coverers_mask[u] & avail_mask
                if opts == 0:
                    return
                deg = opts.bit_count()
                if deg < best_deg:
                    best_deg = deg
                    best_u = u
                    best_opts = opts
                    if deg == 1:
                        break
                um ^= lsb

            if best_deg == 1:
                x = best_opts.bit_length() - 1
                chosen_mask |= 1 << x
                chosen_size += 1
                avail_mask &= ~closed_adj[x]
                uncovered_mask &= ~covers_mask[x]
            else:
                break

        if uncovered_mask == 0:
            if chosen_size < best_size:
                best_size = chosen_size
                best_mask = chosen_mask
            return

        if chosen_size + 1 >= best_size:
            return

        # Admissible lower bound: ceiling(|uncovered| / max single-vertex coverage)
        max_cov = 0
        am = avail_mask
        while am:
            lsb = am & -am
            x = lsb.bit_length() - 1
            c = (covers_mask[x] & uncovered_mask).bit_count()
            if c > max_cov:
                max_cov = c
            am ^= lsb
        if max_cov == 0:
            return
        unc_count = uncovered_mask.bit_count()
        lb = (unc_count + max_cov - 1) // max_cov
        if chosen_size + lb >= best_size:
            return

        # Branch on the MRV uncovered vertex best_u; order candidates by coverage
        candidates: List[int] = []
        om = best_opts
        while om:
            lsb = om & -om
            candidates.append(lsb.bit_length() - 1)
            om ^= lsb
        candidates.sort(key=lambda x: (covers_mask[x] & uncovered_mask).bit_count(), reverse=True)

        cur_avail = avail_mask
        for x in candidates:
            if chosen_size + 1 >= best_size:
                break
            search(
                chosen_mask | (1 << x),
                chosen_size + 1,
                cur_avail & ~closed_adj[x],
                uncovered_mask & ~covers_mask[x],
            )
            cur_avail &= ~(1 << x)

    search(0, 0, all_mask, all_mask)
    if best_size > n:
        return None

    best_K = {u for u in range(n) if (best_mask >> u) & 1}
    if strong:
        assert is_strong_2kernel(n, S, T, out_adj, r1, r2, best_K)
    else:
        assert is_2kernel(n, out_adj, r2, best_K)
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
    instances = [
        (1, 6, False),  # Boundary case in G_{k,m}: |V|=38, min_strong=19 = |V|/2
        (1, 7, True),   # Smallest counterexample in G_{k,m}: |V|=43, min_strong=22 > 21.5
        (1, 8, True),
        (2, 5, True),
        (5, 10, True),
        (10, 10, True),
        (20, 10, True),
    ]
    general_crosscheck_set = {(1, 6), (1, 7), (2, 5)}
    print(
        "Verifying G_{k,m} for the Section 2 strong 2-kernel question of "
        "Nguyen, Scott, and Seymour (EJC 33(1), 2026, #P1.32; arXiv:2409.05039):"
    )
    milp_available: Optional[bool] = None
    for k, m, expect_counterexample in instances:
        n, S, T, out_adj, in_adj, meta = build_G(k, m)
        check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)
        r1, r2 = compute_reach(n, out_adj)
        K_std = {meta["v"], meta["d"]}
        assert is_2kernel(n, out_adj, r2, K_std)
        assert not is_strong_2kernel(n, S, T, out_adj, r1, r2, K_std)

        min_strong, _ = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
        expected = (2 * k + 1) * m + 1
        assert min_strong == expected, f"Mismatch: {min_strong} != {expected}"
        if expect_counterexample:
            assert min_strong > n / 2, f"Expected counterexample: {min_strong} <= {n/2}"
        else:
            assert min_strong <= n / 2, f"Expected non-counterexample: {min_strong} > {n/2}"

        notes: List[str] = []
        if (k, m) in general_crosscheck_set:
            gen_strong = exact_min_2kernel_general(n, S, T, out_adj, strong=True)
            gen_std = exact_min_2kernel_general(n, S, T, out_adj, strong=False)
            assert gen_strong is not None and gen_strong[0] == min_strong
            assert gen_std is not None and gen_std[0] == 2
            notes.append(f"[general exact solver: PASSED (strong={gen_strong[0]}, std={gen_std[0]})]")

        if n <= 60:
            mc = milp_crosscheck(n, S, T, out_adj)
            if mc is not None:
                milp_available = True
                assert mc[0] == min_strong and mc[1] == 2
                notes.append(f"[MILP cross-check: PASSED (strong={mc[0]}, std={mc[1]})]")
            else:
                milp_available = False
                notes.append("[MILP cross-check: SKIPPED (scipy not installed)]")

        status = "counterexample" if expect_counterexample else "boundary (<= |V|/2)"
        note_str = (" " + " ".join(notes)) if notes else ""
        print(
            f"  G({k:2d}, {m:2d}) [{status:19s}]: |V|={n:4d} (|T|={len(T):2d}, |S|={len(S):4d}), "
            f"|V|/2={n/2:6.1f}, min_strong={min_strong:4d} ({min_strong/n:.4f}), "
            f"std=2{note_str}"
        )

    milp_summary = (
        "PASSED" if milp_available else "SKIPPED (scipy not installed)"
    )
    print(f"All instances verified successfully. [MILP cross-check: {milp_summary}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
