import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from math import comb, factorial

from gammapos.core import (
    adjacent_des, adjacent_ides, audit, census, coeffs, complement,
    covariance, cycles, des, eulerian_row, excedances, expand_gamma,
    gamma_coeffs, ides, inverse, is_gamma_positive, left_peak_set,
    lr_maxima, moments, peak_numbers, peak_polynomials, peak_set, peaks,
    reverse, reverse_complement, right_peak_set, trim, valley_set,
    valleys,
)


class TestStats(unittest.TestCase):
    def test_examples(self):
        w = (2, 5, 1, 4, 3)
        self.assertEqual(peak_set(w), (2, 4))
        self.assertEqual(valley_set(w), (3,))
        self.assertEqual(des(w), 2)
        # positions: 1->3, 2->1, 3->5, 4->4, 5->2 (1-based)
        self.assertEqual(ides(w), 3)  # i=1: 3>1, i=3: 5>4, i=4: 4>2
        self.assertEqual(inverse(w), (3, 1, 5, 4, 2))

    def test_identity_and_reverse(self):
        for n in range(1, 8):
            ident = tuple(range(1, n + 1))
            rev = tuple(range(n, 0, -1))
            self.assertEqual((ides(ident), peaks(ident)), (0, 0))
            self.assertEqual((ides(rev), peaks(rev)), (n - 1, 0))


class TestGammaBasis(unittest.TestCase):
    def test_roundtrip(self):
        for shift, gammas, degree in [(0, [1, 0, 0], 5), (1, [112, 448, 256], 5),
                                      (2, [3, 7], 3), (0, [5], 0)]:
            c = expand_gamma(shift, gammas, degree)
            self.assertEqual(gamma_coeffs(c), (shift, gammas))

    def test_non_palindromic(self):
        self.assertIsNone(gamma_coeffs([1, 2, 3]))
        self.assertFalse(is_gamma_positive([0, 84, 378, 606, 416, 132, 19, 1]))

    def test_palindromic_but_negative_gamma(self):
        # pk=0, val=0 class at n=8: identity + reverse only.
        c = [1, 0, 0, 0, 0, 0, 0, 1]
        self.assertEqual(gamma_coeffs(c), (0, [1, -7, 14, -7]))
        self.assertFalse(is_gamma_positive(c))


class TestPeakPolynomials(unittest.TestCase):
    def test_gamma_positive_up_to_8(self):
        for n in range(1, 9):
            for k, c in peak_polynomials(n).items():
                self.assertTrue(is_gamma_positive(c), (n, k, c))

    def test_shift_and_degree_pattern(self):
        # k=0: support 0..n-1.  k>=1: support exactly 1..n-2
        # (ides=0 is the identity, ides=n-1 the reverse, both peak-free).
        for n in range(3, 9):
            for k, c in peak_polynomials(n).items():
                shift, trimmed = trim(c)
                if k == 0:
                    self.assertEqual((shift, len(trimmed) - 1), (0, n - 1))
                else:
                    self.assertEqual((shift, len(trimmed) - 1), (1, n - 3))

    def test_peak_free_is_binomial(self):
        for n in range(1, 9):
            c = peak_polynomials(n)[0]
            self.assertEqual(c, [comb(n - 1, j) for j in range(n)])
            self.assertEqual(gamma_coeffs(c)[1][0], 1)
            self.assertTrue(all(g == 0 for g in gamma_coeffs(c)[1][1:]))

    def test_peak_free_valley_shape(self):
        n = 7
        count = 0
        for w in permutations(range(1, n + 1)):
            if peaks(w) == 0:
                count += 1
                s = min(range(n), key=lambda i: w[i])
                self.assertTrue(all(w[i] > w[i + 1] for i in range(s)))
                self.assertTrue(all(w[i] < w[i + 1] for i in range(s, n - 1)))
        self.assertEqual(count, 2 ** (n - 1))

    def test_known_values_n8(self):
        polys = peak_polynomials(8)
        self.assertEqual(polys[1], [0, 112, 1008, 2720, 2720, 1008, 112, 0])
        self.assertEqual(gamma_coeffs(polys[1]), (1, [112, 448, 256]))
        self.assertEqual(gamma_coeffs(polys[3]), (1, [16, 592, 1344]))

    def test_sum_is_eulerian(self):
        for n in range(1, 9):
            polys = peak_polynomials(n)
            total = [sum(polys[k][j] for k in polys) for j in range(n)]
            self.assertEqual(total, eulerian_row(n))
            self.assertEqual(sum(total), factorial(n))


class TestDescentContrast(unittest.TestCase):
    def test_des_polynomial_is_single_gamma_term(self):
        # des by peak count collapses: C * x^k (1+x)^{n-1-2k}.
        for n in range(1, 9):
            for k, c in peak_polynomials(n, stat=des).items():
                shift, gammas = gamma_coeffs(c)
                self.assertEqual(shift, k)
                self.assertGreater(gammas[0], 0)
                self.assertTrue(all(g == 0 for g in gammas[1:]))

    def test_eulerian_gamma_is_des_leading_coefficients(self):
        n = 8
        eulerian_gamma = gamma_coeffs(eulerian_row(n))[1]
        leading = [gamma_coeffs(c)[1][0]
                   for _, c in sorted(peak_polynomials(n, stat=des).items())]
        self.assertEqual(eulerian_gamma, leading)
        self.assertEqual(eulerian_gamma, [1, 240, 3072, 3968])

    def test_ides_differs_from_des_when_peaks_present(self):
        n = 8
        ides_polys = peak_polynomials(n, stat=ides)
        des_polys = peak_polynomials(n, stat=des)
        self.assertEqual(ides_polys[0], des_polys[0])
        for k in (1, 2, 3):
            self.assertNotEqual(ides_polys[k], des_polys[k])


class TestRefinements(unittest.TestCase):
    def test_peak_set_and_valley_set_refinements_hold(self):
        for n in (6, 7, 8):
            for key in (peak_set, valley_set):
                ok, bad = audit(n, key)
                self.assertEqual(bad, [])
                self.assertGreater(ok, 1)

    def test_left_right_peak_sets_fail(self):
        for key in (left_peak_set, right_peak_set):
            ok, bad = audit(7, key)
            self.assertGreater(len(bad), ok)

    def test_inverse_peak_set_fails(self):
        ok, bad = audit(8, lambda w: peak_set(inverse(w)))
        self.assertEqual((ok, len(bad)), (2, 19))

    def test_peak_set_with_des_fails(self):
        # The inverse in "inverse descent" is load-bearing.
        ok, bad = audit(8, peak_set, stat=des)
        self.assertEqual((ok, len(bad)), (2, 19))

    def test_joint_refinements_fail(self):
        ok, bad = audit(8, lambda w: (peaks(w), valleys(w)))
        self.assertEqual((ok, len(bad)), (6, 4))
        ok, bad = audit(8, lambda w: (peaks(w), excedances(w)))
        self.assertGreater(len(bad), 15)


class TestInvolutions(unittest.TestCase):
    def test_transformation_rules(self):
        n = 7
        for w in permutations(range(1, n + 1)):
            self.assertEqual(peaks(reverse(w)), peaks(w))
            self.assertEqual(ides(reverse(w)), n - 1 - ides(w))
            self.assertEqual(peaks(complement(w)), valleys(w))
            self.assertEqual(ides(complement(w)), n - 1 - ides(w))
            self.assertEqual(ides(inverse(w)), des(w))
            self.assertEqual(des(inverse(w)), ides(w))
            self.assertEqual(peaks(reverse_complement(w)), valleys(w))

    def test_peak_set_mirror_symmetry(self):
        n = 8
        by = census(n, peak_set)
        for pset, counter in by.items():
            mirror = tuple(sorted(n + 1 - i for i in pset))
            self.assertEqual(coeffs(counter, n), coeffs(by[mirror], n))


class TestMoments(unittest.TestCase):
    def test_mean_is_center_exactly(self):
        for n in (5, 6, 7, 8):
            by = census(n, peaks)
            for k, counter in by.items():
                _, mean, _ = moments(counter)
                self.assertEqual(mean, Fraction(n - 1, 2))

    def test_variance_shrinks_with_peaks(self):
        n = 8
        by = census(n, peaks)
        variances = [moments(by[k])[2] for k in sorted(by)]
        self.assertEqual(variances[0], Fraction(7, 4))
        self.assertTrue(all(a > b for a, b in zip(variances, variances[1:])))

    def test_des_ides_covariance_positive_but_decaying(self):
        n = 8
        joint = defaultdict(Counter)
        for w in permutations(range(1, n + 1)):
            joint[peaks(w)][(des(w), ides(w))] += 1
        covs = [covariance(joint[k]) for k in sorted(joint)]
        self.assertTrue(all(c > 0 for c in covs))
        self.assertTrue(all(a > b for a, b in zip(covs, covs[1:])))


class TestGammaInterpretationHunt(unittest.TestCase):
    def test_gamma0_counts_minimal_ides(self):
        n = 8
        for k, c in peak_polynomials(n).items():
            shift, gammas = gamma_coeffs(c)
            self.assertEqual(gammas[0], c[shift])

    def test_no_adjacent_descent_overcounts_gamma(self):
        # Foata-Strehl style guess: gamma_i = #{pk=k, ides=shift+i,
        # no adjacent descents}.  It overcounts for i>=1 at n=8.
        n = 8
        for k in (1, 2, 3):
            shift, gammas = gamma_coeffs(peak_polynomials(n)[k])
            cnt = Counter(ides(w) for w in permutations(range(1, n + 1))
                          if peaks(w) == k and adjacent_des(w) == 0)
            guess = [cnt[shift + i] for i in range(len(gammas))]
            self.assertEqual(guess[0], gammas[0])
            self.assertTrue(any(g > t for g, t in zip(guess[1:], gammas[1:])))


if __name__ == "__main__":
    unittest.main()
