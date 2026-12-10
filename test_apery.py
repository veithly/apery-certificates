import random
import unittest
from math import gcd

from apery import AperyCertificate, largest_parity_gap, solve, verify


def brute(generators, limit):
    can = [True] + [False] * limit
    for n in range(1, limit + 1):
        can[n] = any(n >= g and can[n - g] for g in generators)
    return can


class AperyTests(unittest.TestCase):
    def test_sylvester(self):
        for a in range(2, 20):
            for b in range(a + 1, 30):
                if gcd(a, b) != 1:
                    continue
                cert = solve([a, b])
                self.assertTrue(verify([a, b], cert))
                self.assertEqual(cert.frobenius, a * b - a - b)

    def test_random_against_dynamic_programming(self):
        rng = random.Random(20261209)
        for _ in range(150):
            gs = [rng.randrange(2, 35) for _ in range(rng.randrange(2, 10))]
            if gcd(*gs) != 1:
                continue
            cert = solve(gs)
            self.assertTrue(verify(gs, cert))
            m = min(gs)
            limit = max(cert.distance) + m + 50
            can = brute(gs, limit)
            for r, d in enumerate(cert.distance):
                self.assertEqual(d, next(n for n in range(r, limit, m) if can[n]))
            for parity in (0, 1):
                gaps = [n for n, yes in enumerate(can) if not yes and n % 2 == parity]
                self.assertEqual(largest_parity_gap(cert, parity), max(gaps, default=None))

    def test_bad_certificates(self):
        cert = solve([5, 7, 9])
        d, via = cert.distance, cert.last_generator
        self.assertTrue(verify([5, 7, 9], cert))
        self.assertFalse(verify([5, 7, 9], AperyCertificate(d[:-1], via)))
        self.assertFalse(verify([5, 7, 9], AperyCertificate(d, (0,) * len(via))))
        self.assertFalse(verify([5, 7, 9], AperyCertificate((0,) + tuple(x + 5 for x in d[1:]), via)))
        # All labels below lie in the semigroup with correct parent paths,
        # but residue 4's label is not minimal (9 is an available edge).
        self.assertFalse(verify([5, 7, 9], AperyCertificate((0, 16, 7, 23, 14), (0, 7, 7, 7, 7))))

    def test_input_and_empty_gap_convention(self):
        for gs in ([], [0, 1], [-3, 5], [6, 10], [True, 3], [2.0, 3]):
            with self.assertRaises(ValueError):
                solve(gs)
        cert = solve([1, 4, 1])
        self.assertTrue(verify([1, 4, 1], cert))
        self.assertEqual(cert.frobenius, -1)
        self.assertIsNone(largest_parity_gap(cert, 0))
        self.assertIsNone(largest_parity_gap(cert, 1))

    def test_redundant_residue_generators(self):
        self.assertEqual(solve([5, 7, 9]), solve([5, 7, 9, 12, 14, 19, 25]))


if __name__ == "__main__":
    unittest.main()
