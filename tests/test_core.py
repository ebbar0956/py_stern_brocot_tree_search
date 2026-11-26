import unittest
from fractions import Fraction

from py_stern_brocot_tree_search import Rational, best_rational_approximation


class TestRational(unittest.TestCase):
    def test_normalises_sign(self):
        r = Rational(2, -4)
        self.assertEqual(r.numerator, -1)
        self.assertEqual(r.denominator, 2)

    def test_reduces_terms(self):
        r = Rational(6, 8)
        self.assertEqual(r.numerator, 3)
        self.assertEqual(r.denominator, 4)

    def test_zero_denominator_rejected(self):
        with self.assertRaises(ValueError):
            Rational(1, 0)

    def test_ordering_is_numeric(self):
        self.assertLess(Rational(1, 3), Rational(1, 2))

    def test_as_fraction_and_float(self):
        r = Rational(3, 4)
        self.assertEqual(r.as_fraction(), Fraction(3, 4))
        self.assertAlmostEqual(r.as_float(), 0.75)


class TestBestRationalApproximation(unittest.TestCase):
    def test_exact_integer(self):
        self.assertEqual(best_rational_approximation(3, 10), Rational(3, 1))

    def test_exact_fraction(self):
        self.assertEqual(best_rational_approximation(Fraction(3, 7), 10), Rational(3, 7))

    def test_pi_with_small_bound(self):
        # 22/7 is the classic approximation with denominator at most 10.
        self.assertEqual(best_rational_approximation(3.141592653589793, 10), Rational(22, 7))

    def test_pi_with_larger_bound(self):
        # 355/113 is the next convergent and fits within 200.
        self.assertEqual(best_rational_approximation(3.141592653589793, 200), Rational(355, 113))

    def test_negative_value(self):
        self.assertEqual(best_rational_approximation(-3.141592653589793, 10), Rational(-22, 7))

    def test_zero(self):
        self.assertEqual(best_rational_approximation(0.0, 5), Rational(0, 1))

    def test_max_denominator_one_returns_nearest_integer(self):
        self.assertEqual(best_rational_approximation(2.6, 1), Rational(3, 1))
        self.assertEqual(best_rational_approximation(2.4, 1), Rational(2, 1))

    def test_tie_breaks_toward_smaller_denominator(self):
        # 1/2 and 2/4 are equally close to 0.5, but 1/2 has the smaller
        # denominator and is preferred.
        self.assertEqual(best_rational_approximation(0.5, 4), Rational(1, 2))

    def test_irrational_within_bound(self):
        # sqrt(2) approximated by 140/99 within denominator 100.
        self.assertEqual(
            best_rational_approximation(2 ** 0.5, 100),
            Rational(140, 99),
        )

    def test_bound_must_be_positive(self):
        with self.assertRaises(ValueError):
            best_rational_approximation(1.0, 0)

    def test_bound_must_be_int(self):
        with self.assertRaises(TypeError):
            best_rational_approximation(1.0, 2.5)  # type: ignore[arg-type]

    def test_unsupported_type_rejected(self):
        with self.assertRaises(TypeError):
            best_rational_approximation("1.5", 10)  # type: ignore[arg-type]

    def test_very_small_value(self):
        # 1/1000 is the best approximation to 0.0009 with denominator <= 1000.
        self.assertEqual(best_rational_approximation(0.0009, 1000), Rational(1, 1000))

    def test_exact_half_with_bound_one(self):
        # 0.5 is equidistant from 0 and 1; our tie-break rule picks the
        # smaller numerator, which is 0.
        self.assertEqual(best_rational_approximation(0.5, 1), Rational(0, 1))


if __name__ == "__main__":
    unittest.main()
