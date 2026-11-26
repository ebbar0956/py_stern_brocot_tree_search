# py_stern_brocot_tree_search

Find the best rational approximation to a real number within a given denominator bound by walking the Stern-Brocot tree.

```python
from py_stern_brocot_tree_search import best_rational_approximation, Rational

best_rational_approximation(3.141592653589793, 10)
# Rational(22, 7)
```

The function returns a `Rational`, a small immutable value object with `numerator` and `denominator` attributes.  It is always in lowest terms and the denominator is always positive.  `Rational` also has `as_fraction()` and `as_float()` helpers, and it compares and hashes like a number.

## Why this exists

The standard library already has `fractions.Fraction.limit_denominator`, which solves the same problem.  This library exists because the Stern-Brocot walk is a useful teaching tool: it shows how the mediant recurrence generates the continued-fraction convergents of a real number without any continued-fraction arithmetic.  The trade-off is speed: `limit_denominator` uses the continued-fraction expansion directly and is faster, while this implementation pays for the tree walk to keep the algorithm visible.

## Behaviour and edge cases

- `max_denominator` must be a positive integer.  Zero or negative values raise `ValueError`; non-integers raise `TypeError`.
- Negative inputs are handled by folding the sign out, searching the positive value, and restoring the sign.
- When two fractions are equally close, the one with the smaller denominator wins; if the denominators are equal, the one with the smaller numerator wins.  So `best_rational_approximation(0.5, 4)` returns `1/2`, and `best_rational_approximation(0.5, 1)` returns `0/1`.
- The search is exact: `Fraction` comparisons are used internally, so binary floating-point inputs are converted to their exact rational value before the walk begins.  This means `best_rational_approximation(0.1, 10)` returns `1/10`, not a fraction that merely rounds to `0.1`.
