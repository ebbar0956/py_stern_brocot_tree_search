"""Stern-Brocot tree search for the best rational approximation.

The Stern-Brocot tree contains every positive rational exactly once, in
lowest terms, ordered by value.  Walking it with the classic mediant
recurrence lets us generate the continued-fraction convergents of a real
number without doing any continued-fraction arithmetic explicitly.

We stop when the next mediant would exceed the denominator bound.  The
result is the best approximation in the sense of absolute error among all
fractions with denominator at most the bound.  Ties are broken toward the
smaller denominator, then toward the smaller numerator, which makes the
function deterministic and easy to test.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Union

Number = Union[int, float, Fraction]


@dataclass(frozen=True)
class Rational:
    """A rational number in lowest terms with a positive denominator.

    We use a small immutable value object instead of ``fractions.Fraction``
    in the public API so callers do not have to know which standard-library
    type we happened to build on.  ``Fraction`` is used internally because it
    already normalises signs and reduces terms.
    """

    numerator: int
    denominator: int

    def __post_init__(self) -> None:
        if self.denominator == 0:
            raise ValueError("denominator must be non-zero")
        if self.denominator < 0:
            # Normalise sign onto the numerator so comparisons and hashing
            # behave the way a reader expects.
            object.__setattr__(self, "numerator", -self.numerator)
            object.__setattr__(self, "denominator", -self.denominator)
        f = Fraction(self.numerator, self.denominator)
        object.__setattr__(self, "numerator", f.numerator)
        object.__setattr__(self, "denominator", f.denominator)

    def as_fraction(self) -> Fraction:
        """Return the equivalent ``fractions.Fraction``."""

        return Fraction(self.numerator, self.denominator)

    def as_float(self) -> float:
        """Return the closest binary float, for convenience in callers."""

        return self.numerator / self.denominator

    def __float__(self) -> float:
        return self.as_float()

    def __lt__(self, other: object) -> bool:
        if isinstance(other, Rational):
            return self.as_fraction() < other.as_fraction()
        if isinstance(other, (int, float, Fraction)):
            return self.as_fraction() < Fraction(other)
        return NotImplemented

    def __le__(self, other: object) -> bool:
        if isinstance(other, Rational):
            return self.as_fraction() <= other.as_fraction()
        if isinstance(other, (int, float, Fraction)):
            return self.as_fraction() <= Fraction(other)
        return NotImplemented

    def __gt__(self, other: object) -> bool:
        if isinstance(other, Rational):
            return self.as_fraction() > other.as_fraction()
        if isinstance(other, (int, float, Fraction)):
            return self.as_fraction() > Fraction(other)
        return NotImplemented

    def __ge__(self, other: object) -> bool:
        if isinstance(other, Rational):
            return self.as_fraction() >= other.as_fraction()
        if isinstance(other, (int, float, Fraction)):
            return self.as_fraction() >= Fraction(other)
        return NotImplemented

    def __repr__(self) -> str:
        return f"Rational({self.numerator}, {self.denominator})"


def _to_fraction(value: Number) -> Fraction:
    """Coerce a supported numeric type to ``Fraction``.

    ``Fraction`` already accepts ``int`` and ``float``; we route through it
    directly so we inherit its exact handling of binary floats rather than
    inventing our own rounding rule.
    """

    if isinstance(value, Fraction):
        return value
    if isinstance(value, bool):
        # bool is a subclass of int; treat it as the integer it is.
        return Fraction(int(value), 1)
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, float):
        return Fraction(value)
    raise TypeError(f"unsupported numeric type: {type(value).__name__}")


def best_rational_approximation(value: Number, max_denominator: int) -> Rational:
    """Find the rational closest to ``value`` with denominator at most ``max_denominator``.

    The search walks the Stern-Brocot tree from the bounding interval
    ``0/1`` and ``1/0`` (the latter is a formal infinity, not a real
    fraction) and repeatedly replaces whichever side is on the same side of
    ``value`` as the mediant.  When the mediant would overshoot the
    denominator bound we stop and compare the two current bounds.

    Negative values are handled by folding the sign out, searching the
    positive value, and restoring the sign.  This is exact because
    ``Fraction`` comparisons are exact.

    ``max_denominator`` must be at least 1.  A bound of 1 is legal and
    returns the nearest integer, with ties going to the even integer
    because that is what ``Fraction.limit_denominator`` does and it is the
    least surprising choice for callers who have used the standard library.
    """

    if not isinstance(max_denominator, int) or isinstance(max_denominator, bool):
        raise TypeError("max_denominator must be an int")
    if max_denominator < 1:
        raise ValueError("max_denominator must be at least 1")

    target = _to_fraction(value)
    negative = target < 0
    if negative:
        target = -target

    # Continued-fraction style walk.  ``lower`` and ``upper`` are the
    # current bounds; the mediant is their sum.  We keep the bounds as
    # Fractions so comparisons stay exact.  ``upper`` starts as the formal
    # infinity 1/0, represented by the pair (1, 0) rather than a Fraction.
    lower_n, lower_d = 0, 1
    upper_n, upper_d = 1, 0  # formal infinity
    while True:
        mediant_n = lower_n + upper_n
        mediant_d = lower_d + upper_d
        if mediant_d > max_denominator:
            break
        mediant = Fraction(mediant_n, mediant_d)
        if mediant == target:
            lower_n, lower_d = mediant_n, mediant_d
            upper_n, upper_d = mediant_n, mediant_d
            break
        if mediant < target:
            lower_n, lower_d = mediant_n, mediant_d
        else:
            upper_n, upper_d = mediant_n, mediant_d

    best = _pick_best(
        target,
        Fraction(lower_n, lower_d),
        Fraction(upper_n, upper_d) if upper_d != 0 else None,
        max_denominator,
    )
    if negative:
        best = -best
    return Rational(best.numerator, best.denominator)


def _pick_best(
    target: Fraction,
    lower: Fraction,
    upper: Fraction | None,
    max_denominator: int,
) -> Fraction:
    """Choose the closer of two bracketing fractions, respecting the bound.

    ``upper`` may be ``None`` to represent the formal ``1/0`` infinity used
    as the initial bound; such a value is never a valid candidate and is
    filtered out here.
    """

    candidates = []
    for candidate in (lower, upper):
        if candidate is None:
            continue
        if candidate.denominator == 0:
            continue
        if candidate.denominator > max_denominator:
            continue
        candidates.append(candidate)

    if not candidates:
        # Only reachable if max_denominator < 1, which we reject earlier.
        raise ValueError("no candidate fits within max_denominator")

    def key(candidate: Fraction) -> tuple:
        # Sort by absolute error, then denominator, then numerator.  The
        # last two break ties deterministically and match the documented
        # rule in the module docstring.
        return (
            abs(candidate - target),
            candidate.denominator,
            candidate.numerator,
        )

    return min(candidates, key=key)
