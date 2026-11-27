import unittest
from verify import (
    build_G,
    check_oriented_no_sources_unique_split,
    compute_reach,
    exact_min_strong_2kernel,
    is_2kernel,
    is_strong_2kernel,
    milp_crosscheck,
)


class TestStrong2KernelCounterexample(unittest.TestCase):
    def test_smallest_counterexample_G1_7(self):
        n, S, T, out_adj, in_adj, meta = build_G(1, 7)
        self.assertEqual(n, 43)
        self.assertEqual(len(T), 6)
        self.assertEqual(len(S), 37)
        check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)

        r1, r2 = compute_reach(n, out_adj)
        K_std = {meta["v"], meta["d"]}
        self.assertTrue(is_2kernel(n, out_adj, r2, K_std))
        self.assertFalse(is_strong_2kernel(n, S, T, out_adj, r1, r2, K_std))

        min_strong, best_K = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
        self.assertEqual(min_strong, 22)
        self.assertGreater(min_strong, n / 2)
        self.assertTrue(is_strong_2kernel(n, S, T, out_adj, r1, r2, best_K))

        mc = milp_crosscheck(n, S, T, out_adj)
        if mc is not None:
            self.assertEqual(mc, (22, 2))

    def test_family_G_k_m(self):
        for k, m in [(1, 8), (2, 5), (3, 5), (5, 10), (10, 10)]:
            n, S, T, out_adj, in_adj, meta = build_G(k, m)
            self.assertEqual(n, (3 * k + 2) * m + 2 * k + 6)
            check_oriented_no_sources_unique_split(n, S, T, out_adj, in_adj)
            min_strong, _ = exact_min_strong_2kernel(n, S, T, out_adj, in_adj)
            self.assertEqual(min_strong, (2 * k + 1) * m + 1)
            self.assertGreater(min_strong, n / 2)


if __name__ == "__main__":
    unittest.main()
