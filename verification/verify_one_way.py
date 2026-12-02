"""Outward-rounded certificate of the continuous one-way optimum.

Interval endpoints are IEEE 754 binary64 values. Each operation rounds
outward by one representable step. Jet propagates the first two radial
derivatives, with the angular parameter held fixed.
"""

from math import nextafter, inf, sqrt
from time import perf_counter

class Interval:
    def __init__(self, a, b=None):
        self.lo = a
        self.hi = a if b is None else b

    def __add__(self, other):
        other = as_interval(other)
        return Interval(nextafter(self.lo + other.lo, -inf), nextafter(self.hi + other.hi, inf))

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return as_interval(other) - self

    def __mul__(self, other):
        other = as_interval(other)
        products = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return Interval(nextafter(min(products), -inf), nextafter(max(products), inf))

    __rmul__ = __mul__

    def inverse(self):
        if self.lo <= 0 <= self.hi:
            raise ValueError('interval reciprocal includes zero')
        return Interval(nextafter(1 / self.hi, -inf), nextafter(1 / self.lo, inf))

    def __truediv__(self, other):
        return self * as_interval(other).inverse()

    def __rtruediv__(self, other):
        return as_interval(other) / self

    def sqrt(self):
        if self.lo < 0:
            raise ValueError('square root enclosure includes negative values')
        return Interval(nextafter(sqrt(self.lo), -inf), nextafter(sqrt(self.hi), inf))

    def squared(self):
        high = max(self.lo * self.lo, self.hi * self.hi)
        low = min(self.lo * self.lo, self.hi * self.hi)
        return Interval(0 if self.lo <= 0 <= self.hi else nextafter(low, -inf), nextafter(high, inf))

def as_interval(x):
    return x if isinstance(x, Interval) else Interval(x)

class Jet:
    def __init__(self, v, d=0, dd=0):
        self.v, self.d, self.dd = map(as_interval, (v, d, dd))

    def __add__(self, other):
        other = as_jet(other)
        return Jet(self.v + other.v, self.d + other.d, self.dd + other.dd)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.dd)

    def __sub__(self, other):
        return self + (-as_jet(other))

    def __rsub__(self, other):
        return as_jet(other) - self

    def __mul__(self, other):
        other = as_jet(other)
        return Jet(self.v * other.v,
                   self.d * other.v + self.v * other.d,
                   self.dd * other.v + 2 * self.d * other.d + self.v * other.dd)

    __rmul__ = __mul__

    def squared(self):
        return Jet(self.v.squared(), 2 * self.v * self.d, 2 * (self.d.squared() + self.v * self.dd))

    def inverse(self):
        v = self.v.inverse()
        d = -v.squared() * self.d
        return Jet(v, d, -2 * v * self.d * d - v.squared() * self.dd)

    def __truediv__(self, other):
        return self * as_jet(other).inverse()

    def __rtruediv__(self, other):
        return as_jet(other) / self

    def sqrt(self):
        v = self.v.sqrt()
        d = self.d / (2 * v)
        return Jet(v, d, (self.dd - 2 * d.squared()) / (2 * v))

def as_jet(x):
    return x if isinstance(x, Jet) else Jet(x)

one_third = Interval(1) / 3
sqrt_two = Interval(2).sqrt()
sqrt_three = Interval(3).sqrt()

def bound(rad, angle):
    # Angle is the tangent of half the polar angle, parametrizing one symmetry sector.
    c = (1 - angle.squared()) / (1 + angle.squared())
    s = 2 * angle / (1 + angle.squared())
    projections = (c, (-c + sqrt_three * s) / 2, (-c - sqrt_three * s) / 2)
    rad = Jet(rad, 1)
    normalization = (1 + rad.squared()).sqrt().inverse()
    x = [1 + normalization] + [
        1 + normalization * (rad * (2 * sqrt_two * one_third * projection) - one_third)
        for projection in projections]
    u = [value.inverse() for value in x]
    S = sum(u)
    p = [value / S for value in u]
    delta = Jet(one_third) - sum(value.squared() for value in p)
    if delta.v.lo <= 0:
        raise ValueError("interval includes inverse points outside the sphere")
    s = [((value - one_third).squared() + delta * (2 * one_third)).sqrt() for value in p]
    return (sum(s) - one_third) / (S * sum(pj * sj for pj, sj in zip(p, s)))

def verify():
    optimum = (25 - Interval(33).sqrt()) / 36
    outer_bound = 1 - (1 + sqrt_two * one_third) / Interval(10).sqrt()
    if max((Interval(4) / 9).hi, outer_bound.hi) >= optimum.lo:
        raise RuntimeError("could not exclude the directions outside the cap")

    # The cap is contained in this dyadic rectangle. Split the radial axis
    # where the certified sign changes from second to first derivative.
    inner_radius = 1 / 32
    radial_limit = 43 / 128
    angle_limit = 75 / 128
    if radial_limit < one_third.hi or angle_limit < sqrt_three.inverse().hi:
        raise RuntimeError("the rectangle does not cover the cap")
    boxes = [
        (0, inner_radius, 0, angle_limit, 0),
        (inner_radius, radial_limit, 0, angle_limit, 0),
    ]
    visited, max_depth = 0, 0
    largest_upper = [-inf, -inf]
    while boxes:
        radius_lo, radius_hi, angle_lo, angle_hi, depth = boxes.pop()
        visited += 1
        max_depth = max(max_depth, depth)
        try:
            enclosure = bound(Interval(radius_lo, radius_hi), Interval(angle_lo, angle_hi))
            region = 0 if radius_hi <= inner_radius else 1
            derivative_upper = enclosure.dd.hi if region == 0 else enclosure.d.hi
            if derivative_upper < 0:
                largest_upper[region] = max(largest_upper[region], derivative_upper)
                continue
        except ValueError:
            # A rough enclosure can cross a domain boundary. Subdividing
            # certifies the domain before it can certify a derivative sign.
            pass
        if depth >= 28:
            raise RuntimeError(f"could not certify {(radius_lo, radius_hi, angle_lo, angle_hi)}")
        if radius_hi - radius_lo >= (angle_hi - angle_lo) / 2:
            midpoint = (radius_lo + radius_hi) / 2
            boxes.extend([
                (radius_lo, midpoint, angle_lo, angle_hi, depth + 1),
                (midpoint, radius_hi, angle_lo, angle_hi, depth + 1),
            ])
        else:
            midpoint = (angle_lo + angle_hi) / 2
            boxes.extend([
                (radius_lo, radius_hi, angle_lo, midpoint, depth + 1),
                (radius_lo, radius_hi, midpoint, angle_hi, depth + 1),
            ])
    print(f"Certified the cap with {visited} boxes and maximum depth {max_depth}.")
    print(f"Upper bounds for the two derivative tests are {largest_upper}.")


if __name__ == "__main__":
    start = perf_counter()
    verify()
    print(f"Elapsed time {perf_counter() - start:.1f} s.")
