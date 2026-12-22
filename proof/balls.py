"""Arithmetic with proven error bounds: numbers are balls (center c, radius r) stored in numpy arrays.

Every operation returns a ball that contains all exact results for operands in the given balls. This uses only the
IEEE rule that +, -, *, / and sqrt are correctly rounded (relative error U = 2^-53; at most 3 U for complex products and
10 U for complex reciprocals). exp, log and atan of numpy are trusted to a relative error of 1e-14.
"""

from fractions import Fraction

import numpy as np

U = 2.0**-53
UP = 1 + 2.0**-46  # covers the rounding inside the computation of a radius
TINY = 1e-300


class Ball:
    __slots__ = ("c", "r")
    __array_priority__ = 100

    def __init__(self, c, r=0.0):
        self.c, self.r = c, r

    def __add__(self, b):
        b = ball(b)
        c = self.c + b.c
        return Ball(c, (self.r + b.r + U * np.abs(c)) * UP)

    __radd__ = __add__

    def __neg__(self):
        return Ball(-self.c, self.r)

    def __sub__(self, b):
        return self + (-ball(b))

    def __rsub__(self, b):
        return ball(b) + (-self)

    def __mul__(self, b):
        b = ball(b)
        c = self.c * b.c
        x, y = np.abs(self.c), np.abs(b.c)
        return Ball(c, (x * b.r + y * self.r + self.r * b.r + 3 * U * x * y + TINY) * UP)

    __rmul__ = __mul__

    def inv(self):
        x = np.abs(self.c)
        low = x * (1 - 2.0**-46) - self.r
        if not np.all(low > 0):
            raise ZeroDivisionError("a ball contains zero")
        c = 1 / self.c
        return Ball(c, (self.r / x / low + 10 * U / x + TINY) * UP * UP)

    def __truediv__(self, b):
        return self * ball(b).inv()

    def __rtruediv__(self, b):
        return ball(b) * self.inv()

    def __getitem__(self, i):
        return Ball(self.c[i], np.broadcast_to(self.r, np.shape(self.c))[i])

    @property
    def shape(self):
        return np.shape(self.c)

    def up(self):
        """Upper bound of the absolute value."""
        return (np.abs(self.c) + self.r) * UP

    def low(self):
        """Lower bound of the absolute value (may be negative if the ball contains zero)."""
        x = np.abs(self.c) * (1 - 2.0**-46) - self.r * UP
        return x

    def conj(self):
        return Ball(np.conj(self.c), self.r)

    def real(self):
        return Ball(np.real(self.c), self.r)

    def imag(self):
        return Ball(np.imag(self.c), self.r)

    def sum(self, axis=None):
        n = np.size(self.c) if axis is None else np.shape(self.c)[axis]
        r = np.broadcast_to(self.r, np.shape(self.c))
        return Ball(self.c.sum(axis), (r.sum(axis) + (n + 2) * U * np.abs(self.c).sum(axis)) * (UP + 4 * n * U))

    def lo(self):
        """Lower end (real balls)."""
        return self.c - self.r * UP - 2 * U * np.abs(self.c)

    def hi(self):
        return self.c + self.r * UP + 2 * U * np.abs(self.c)


def ball(x):
    return x if isinstance(x, Ball) else Ball(x, 0.0)


PI = Ball(np.pi, 1.3e-16)


def hull(a, b):
    """Ball around the real interval [a, b]."""
    c = 0.5 * (np.asarray(a, float) + b)
    return Ball(c, np.maximum(b - c, c - a) * UP + 4 * U * np.abs(c) + TINY)


def sqrt(x):
    if not np.all(x.lo() > 0):
        raise ValueError("square root of a ball that is not positive")
    c = np.sqrt(x.c)
    return Ball(c, (x.r / (c * (1 - 1e-15) + np.sqrt(np.maximum(x.lo(), 0))) + U * c) * UP)


def exp(x):
    c = np.exp(x.c)
    return Ball(c, (np.abs(c) * (np.expm1(x.r) * (1 + 1e-14) + 1e-14)) * UP)


def log(x):
    if not np.all(x.lo() > 0):
        raise ValueError("logarithm of a ball that is not positive")
    c = np.log(x.c)
    return Ball(c, (x.r / x.lo() + 1e-14 * np.abs(c) + 1e-16) * UP)


def dot(V, a, tail=0.0):
    """sum_n V[i, n] a[n, ...], where V[i, n] is the computed n-th power of a number tau with |tau| <= 1. The result holds
    for all numbers within 1.2e-15 of tau (Gauss nodes and panel edges are known to this accuracy)."""
    c = np.tensordot(V, a.c, (1, 0))
    W = np.abs(V)
    n = np.arange(V.shape[1], dtype=float).reshape((-1,) + (1,) * (a.c.ndim - 1))
    A = np.abs(a.c)
    r = np.tensordot(W, a.r + (len(n) + 6 * n + 4) * U * A, (1, 0)) + 1.3e-15 * (n * (A + a.r)).sum(0)
    return Ball(c, (r + tail) * (UP + 8 * len(n) * U))


def gauss(m):
    """Gauss-Legendre rule on [-1, 1]. Each node is proven to lie within 1e-15 of the number returned, by sign changes of
    the Legendre polynomial in exact arithmetic."""
    x, _ = np.polynomial.legendre.leggauss(m)

    def leg(y):
        p, q = Fraction(1), y
        for n in range(1, m):
            p, q = q, ((2 * n + 1) * y * q - n * p) / (n + 1)
        return p, q  # P_{m-1}, P_m

    d, w = Fraction(1, 10**15), []
    for a in x:
        a = Fraction(float(a))
        assert leg(a - d)[1] * leg(a + d)[1] < 0
        p, q = leg(a)
        dp = float(m * (p - a * q) / (1 - a * a))  # derivative at the center; |P_m''| <= m^4/3
        w.append(Ball(dp, 2 * U * abs(dp) + 1.1e-15 * m**4 / 3))
    dp = Ball(np.array([b.c for b in w]), np.array([b.r for b in w]))
    node = Ball(x, 1.1e-15)
    return x, 2 / ((1 - node * node) * dp * dp), 1.1e-15


def gauss_error(M, m, theta):
    """Bound for the error of m-point Gauss quadrature on [-1, 1] if |f| <= M on the disc |z| <= theta (theta > 1)."""
    rho = (theta + np.sqrt(theta**2 - 1)) * (1 - 1e-12)
    return 64 / 15 * M * rho ** (-2 * m) / (1 - rho**-2) * (1 + 1e-12)
