import io
import random
import unittest
from contextlib import redirect_stdout
from typing import List, Optional, Set, Tuple

from verify import (
    build_G,
    check_oriented_no_sources_unique_split,
    compute_reach,
    exact_min_2kernel_general,
    exact_min_strong_2kernel,
    is_2kernel,
    is_strong_2kernel,
    main,
    milp_crosscheck,
)


def brute_force_min_2kernel(
    n: int,
    S: List[int],
    T: List[int],
    out_adj: List[Set[int]],
    strong: bool = True,
) -> Optional[int]:
    """Exhaustive 2^n reference solver using only the definitions."""
    r1, r2 = compute_reach(n, out_adj)
    best: Optional[int] = None
    for mask in range(1 << n):
        sz = mask.bit_count()
        if best is not None and sz >= best:
            continue
        K = {u for u in range(n) if (mask >> u) & 1}
        ok = (
            is_strong_2kernel(n, S, T, out_adj, r1, r2, K)
            if strong
            else is_2kernel(n, out_adj, r2, K)
        )
        if ok:
            best = sz
    return best


def random_split_digraph(
    rng: random.Random, n: int, t_size: int, edge_prob: float
) -> Tuple[List[int], List[int], List[Set[int]]]:
    """Generate a random split digraph with |T| = t_size and |S| = n - t_size."""
    T = list(range(t_size))
    S = list(range(t_size, n))
    out_adj: List[Set[int]] = [set() for _ in range(n)]
    for i in range(t_size):
        for j in range(i + 1, t_size):
            if rng.random() < 0.5:
                out_adj[T[i]].add(T[j])
            else:
                out_adj[T[j]].add(T[i])
    for s in S:
        for t in T:
            if rng.random() < edge_prob:
                if rng.random() < 0.5:
                    out_adj[s].add(t)
                else:
                    out_adj[t].add(s)
    return S, T, out_adj


class TestStrong2KernelCounterexample(unittest.TestCase):
    def test_general_solver_against_bruteforce_on_random_split_digraphs(self):
        rng = random.Random(20260132)
        for trial in range(100):
            n = rng.randint(4, 12)
            t_size = rng.randint(1, n - 1)
            edge_prob = rng.choice([0.15, 0.35, 0.6, 0.85])
            S, T, out_adj = random_split_digraph(rng, n, t_size, edge_prob)

            for strong in (True, False):
                bf = brute_force_min_2kernel(n, S, T, out_adj, strong=strong)
                res = exact_min_2kernel_general(n, S, T, out_adj, strong=strong)
                if bf is None:
                    self.assertIsNone(
                        res,
                        f"Trial {trial} (strong={strong}): solver found {res} when brute force found None",
                    )
                else:
                    self.assertIsNotNone(
                        res,
                        f"Trial {trial} (strong={strong}): solver returned None when brute force found {bf}",
                    )
                    assert res is not None
                    self.assertEqual(
                        res[0],
                        bf,
                        f"Trial {trial} (strong={strong}): solver={res[0]} != brute_force={bf}",
                    )

    def test_general_solver_crosscheck_G1_6_G1_7_G2_5(self):
        cases = [
            (1, 6, 38, 19, False),
            (1, 7, 43, 22, True),
            (2, 5, 50, 26, True),
        ]
        for k, m, expected_n, expected_strong, is_ce in cases:
            n, S, T, out_adj, in_adj, meta = build_G(k, m)
            self.assertEqual(n, expected_n)
            check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)

            r1, r2 = compute_reach(n, out_adj)
            K_std = {meta["v"], meta["d"]}
            self.assertTrue(is_2kernel(n, out_adj, r2, K_std))
            self.assertFalse(is_strong_2kernel(n, S, T, out_adj, r1, r2, K_std))

            struct_strong, struct_K = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
            self.assertEqual(struct_strong, expected_strong)
            self.assertTrue(is_strong_2kernel(n, S, T, out_adj, r1, r2, struct_K))

            gen_strong = exact_min_2kernel_general(n, S, T, out_adj, strong=True)
            self.assertIsNotNone(gen_strong)
            assert gen_strong is not None
            self.assertEqual(gen_strong[0], expected_strong)
            self.assertTrue(is_strong_2kernel(n, S, T, out_adj, r1, r2, gen_strong[1]))

            gen_std = exact_min_2kernel_general(n, S, T, out_adj, strong=False)
            self.assertIsNotNone(gen_std)
            assert gen_std is not None
            self.assertEqual(gen_std[0], 2)
            self.assertTrue(is_2kernel(n, out_adj, r2, gen_std[1]))

            if is_ce:
                self.assertGreater(expected_strong, n / 2)
            else:
                self.assertEqual(expected_strong, n / 2)

            mc = milp_crosscheck(n, S, T, out_adj)
            if mc is not None:
                self.assertEqual(mc, (expected_strong, 2))

    def test_G1_7_is_smallest_counterexample_in_family(self):
        # Verify no (k, m) with |V(G_{k,m})| < 43 has min_strong > |V|/2
        for k in range(1, 20):
            for m in range(1, 20):
                n = (3 * k + 2) * m + 2 * k + 6
                if n >= 43:
                    continue
                min_strong = (2 * k + 1) * m + 1
                self.assertLessEqual(
                    min_strong,
                    n / 2,
                    f"G({k}, {m}) has |V|={n} < 43 and min_strong={min_strong} > {n/2}",
                )

    def test_family_G_k_m(self):
        for k, m in [(1, 8), (2, 5), (3, 5), (5, 10), (10, 10)]:
            n, S, T, out_adj, in_adj, _ = build_G(k, m)
            self.assertEqual(n, (3 * k + 2) * m + 2 * k + 6)
            check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)
            min_strong, _ = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
            self.assertEqual(min_strong, (2 * k + 1) * m + 1)
            self.assertGreater(min_strong, n / 2)

    def test_cli_reports_milp_status_explicitly(self):
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = main()
        self.assertEqual(rc, 0)
        out = buf.getvalue()
        self.assertIn("[general exact solver: PASSED", out)
        self.assertTrue(
            "[MILP cross-check: PASSED" in out
            or "[MILP cross-check: SKIPPED (scipy not installed)]" in out,
            f"Expected explicit MILP status in CLI output, got:\n{out}",
        )


if __name__ == "__main__":
    unittest.main()
