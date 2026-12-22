"""Sums over high Euclidean modes with proven errors. Units 2M = 1, s = 1/r, F = 1 - s.

For -u'' + Q u = delta in x with Q = w^2 + F (l(l+1) s^2 + s^3) put lam = l + 1/2, X = w^2 + F lam^2 s^2,
t = F lam^2 s^2 / X, e = s^2 / X. The Green function on the diagonal is compared with
  g = (1 + e A1 + e^2 A2) / (2 sqrt X),   error at most K e^3 / (2 sqrt X)   if e <= 1/40, K = 2.
"""

from fractions import Fraction as Fr
from math import comb, factorial

import numpy as np

from balls import U, UP, Ball, ball, hull

K, E0 = Fr(2), Fr(1, 40)


class Poly:
    """Polynomial with rational coefficients in (s, t, e)."""

    def __init__(self, d):
        self.d = {k: Fr(v) for k, v in d.items() if v}

    def __add__(self, b):
        d = dict(self.d)
        for k, v in poly(b).d.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __mul__(self, b):
        d = {}
        for k, v in self.d.items():
            for q, u in poly(b).d.items():
                m = tuple(i + j for i, j in zip(k, q))
                d[m] = d.get(m, 0) + u * v
        return Poly(d)

    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, b):
        return self + poly(b) * -1

    def __rsub__(self, b):
        return poly(b) - self

    def diff(self, i):
        return Poly({k[:i] + (k[i] - 1,) + k[i + 1:]: v * k[i] for k, v in self.d.items() if k[i]})


def poly(b):
    return b if isinstance(b, Poly) else Poly({(0, 0, 0): Fr(b)})


s, t, e = (Poly({tuple(int(i == j) for i in range(3)): 1}) for j in range(3))
F, V1 = 1 - s, 3 * s - 2


def D(p):
    """(1/s) d/dx: s' = -s^2 F, t' = s t (1-t) V1, e' = -s e (2F + t V1)."""
    return p.diff(0) * (-1 * s * F) + p.diff(1) * (t * (1 - t) * V1) - p.diff(2) * (e * (2 * F + t * V1))


X1 = t * V1  # X'/(s X)
X2 = D(X1) - F * X1 + X1 * X1  # X''/(s^2 X)


def defect(u):
    """u^2 (Q[g] - Q)/X for g = u/(2 sqrt X), where Q[g] = (1 + 2 g g'' - g'^2)/(4 g^2) is the potential that belongs to g."""
    du = D(u)
    d2 = D(du) - F * du
    a = du - Fr(1, 2) * u * X1
    return 1 + e * (Fr(1, 2) * (u * d2 - du * du) - Fr(1, 4) * u * u * (X2 - X1 * X1) + Fr(1, 4) * a * a) - u * u * (1 + e * F * (s - Fr(1, 4)))


def order(p, n):
    return Poly({(a, b, 0): v for (a, b, c), v in p.d.items() if c == n})


A1 = order(defect(poly(1)), 1) * Fr(1, 2)
A2 = order(defect(1 + e * A1), 2) * Fr(1, 2)


def dense(p, shape=None):
    shape = shape or [max(k[i] for k in p.d) + 1 for i in range(3)]
    c = np.zeros(shape)
    for k, v in p.d.items():
        c[k] = float(v)
    return c


def shift(m, x0, h):
    """Matrix that turns coefficients in x into coefficients in y, x = x0 + h y."""
    return np.array([[comb(j, i) * x0 ** (j - i) * h**i if j >= i else 0.0 for j in range(m)] for i in range(m)])


def largest(p, box, cells):
    """Upper bound of a polynomial on a box: Taylor polynomial on each cell, all but the constant term by absolute values."""
    c = dense(p)
    ax = [np.array([shift(c.shape[i], lo + (hi - lo) * (j + 0.5) / n, (hi - lo) / (2 * n)) for j in range(n)])
          for i, ((lo, hi), n) in enumerate(zip(box, cells))]
    v = np.einsum("aip,bjq,ckr,pqr->abcijk", *ax, c, optimize=True)
    top = v[..., 0, 0, 0] + np.abs(v).sum((3, 4, 5)) - np.abs(v[..., 0, 0, 0])
    size = np.einsum("a,b,c,abc->", *[max(abs(lo), abs(hi)) ** np.arange(m) for (lo, hi), m in zip(box, c.shape)], np.abs(c))
    return top.max() + 1e-12 * size


def check():
    """The sub- and supersolution property: returns two numbers that must be negative, and the size of A1 and A2."""
    out = []
    box, cells = ((0, 1), (0, 1), (0, float(E0))), (40, 40, 6)
    for sign in (1, -1):
        p = defect(1 + e * A1 + e * e * A2 + sign * K * e * e * e)
        assert all(k[2] >= 3 for k in p.d)
        out.append(largest(sign * Poly({(a, b, c - 3): v for (a, b, c), v in p.d.items()}), box, cells))
    size = [max(largest(A, box, (30, 30, 1)), largest(-A, box, (30, 30, 1))) for A in (A1, A2)]
    return out, size


# gamma = (1/2) X^(-1/2) sum_p c_p(s) w^(2m) X^(-j-m): expansion in y = w^2/X, t = 1 - y
def in_y(p):
    """Coefficients (as polynomials in s) of p(s, 1 - y) in powers of y."""
    out = {}
    for (a, b, _), v in p.d.items():
        for m in range(b + 1):
            q = out.setdefault(m, {})
            q[a] = q.get(a, 0) + v * comb(b, m) * (-1) ** m
    return {m: {a: v for a, v in q.items() if v} for m, q in out.items() if any(q.values())}


TERMS = [(0, 0, {0: Fr(1)})] + [(1, m, q) for m, q in in_y(A1).items()] + [(2, m, q) for m, q in in_y(A2).items()]


def sixth(q):
    """d^6/dy^6 of y (1+y^2)^(-q) = N(y) (1+y^2)^(-q-6): the coefficients of N."""
    n, p = {1: Fr(1)}, q
    for _ in range(6):
        d = {}
        for j, v in n.items():
            if j:
                d[j - 1] = d.get(j - 1, 0) + j * v
                d[j + 1] = d.get(j + 1, 0) + j * v
            d[j + 1] = d.get(j + 1, 0) - 2 * p * v
        n, p = d, p + 1
    return {j: abs(v) for j, v in n.items() if v}


def ev(q, x):
    """Polynomial {power: coefficient} at a ball."""
    out = Ball(np.zeros_like(x.c), np.zeros(np.shape(x.c)))
    for a in range(max(q), -1, -1):
        out = out * x + Ball(float(q.get(a, 0)), abs(float(q.get(a, 0))) * 2 * U)
    return out


def ipow(x, n):
    """Integer power."""
    if n < 0:
        return ipow(x, -n).inv()
    out = ball(np.ones_like(x.c))
    for _ in range(n):
        out = out * x
    return out


def csqrt(x):
    """Principal square root of balls that lie in the right half plane."""
    c = np.sqrt(x.c)
    assert np.all(np.real(x.c) > x.r)
    return Ball(c, (x.r / np.real(c) + 4 * U * np.abs(c)) * UP * UP)


def tail(r, w, l0):
    """sum_{l >= l0} [ (2l+1) g_l / r^2 - 1/sqrt(r(r-1)) ] for the comparison function g; r, w balls (broadcast), l0 > 0 exact.

    Euler-Maclaurin summation with three derivative terms and a bound of the remainder. Analytic in r and w.
    """
    s_ = 1 / r
    F_ = 1 - s_
    a = F_ * s_ * s_
    w2 = w * w
    X0 = w2 + a * (l0 * l0)
    rX, ra = csqrt(X0), csqrt(a)
    iX = 1 / X0
    out = -(s_ * s_ / a) * w2 / (rX + ra * l0)  # integral of the leading term minus 1/sqrt(r(r-1))
    # jet of X in h = lam - l0: X = X0 + 2 a l0 h + a h^2; powers by recurrence
    u, v = 2 * a * l0 * iX, a * iX
    up = lambda b: b.up()  # noqa: E731
    rem = 0.0
    aw = np.maximum(np.real(w.c) + w.r, 0) if np.isrealobj(w.c) else up(w)
    Xlow = X0.low()
    # complex arguments: |w^2 + a lam^2| >= cos(d/2) (|w|^2 + |a| lam^2), where d is the angle between w^2 and a
    spread = lambda b: np.arcsin(np.minimum(b.r / np.abs(b.c), 1.0)) if np.iscomplexobj(b.c) else 0.0  # noqa: E731
    if np.iscomplexobj(X0.c):
        d = np.abs(np.angle(w2.c) - np.angle(a.c)) + spread(w2) + spread(a) + 1e-14
        assert np.all(d < 2.0)
        turn = 1 / np.cos(d / 2)
    else:
        turn = 1.0
    for j, m, q in TERMS:
        C = ev(q, s_) * ipow(s_, 2 + 2 * j) * ipow(w2, m)
        p = j + m
        if p:
            out = out + C * rX * ipow(iX, p) / (2 * a * (p - 0.5))
        qq = p + 0.5
        base = C * ipow(iX, p) / rX  # C X0^(-q)
        c = [ball(np.ones_like(X0.c))]  # (1 + u h + v h^2)^(-q)
        for n in range(1, 6):
            x = -(u * c[n - 1] * (qq + n - 1))
            if n > 1:
                x = x - v * c[n - 2] * (2 * qq + n - 2)
            c.append(x / float(n))
        f1 = c[1] * l0 + c[0]  # Taylor coefficients of lam X^(-q)/X0^(-q)
        f3 = c[3] * l0 + c[2]
        f5 = c[5] * l0 + c[4]
        out = out + base * (f1 / 24.0 - f3 * (7.0 * 6 / 5760) + f5 * (31.0 * 120 / 967680))
        for i, nn in sixth(Fr(2 * p + 1, 2)).items():
            rem = rem + up(C) * up(a) ** 2 * float(nn) * aw ** (7 - i) * Xlow ** ((i + 1) / 2 - qq - 6) / (2 * qq + 11 - i) * turn ** (qq + 6)
    return Ball(out.c, (out.r + 3.4e-5 * rem) * UP)


def tail_error(r0, r1, w, l0):
    """Bound of |sum_{l >= l0} (2l+1) (g_l - comparison)| / r^2 on r0 <= r <= r1: sum of 2 K lam s^8 X^(-7/2)/2, by the integral plus the largest term."""
    b = lambda r: (1 - 1 / r) / r**2  # noqa: E731
    a = np.minimum(b(r0), b(r1)) * (1 - 1e-12)  # b has a single maximum
    lam = l0 + 0.5
    X = w * w + a * lam**2
    top = np.maximum(lam, w / np.sqrt(6 * a))
    return float(K) * (r0**-6 / (5 * (1 - 1 / r0)) * X**-2.5 + r0**-8 * top * (w * w + a * top**2) ** -3.5) * (1 + 1e-9)


def cut_error(r0, l0):
    """The comparison holds only where e <= 1/40. If this fails inside radius rc, boundary terms at rc appear. Bound of their sum over l >= l0."""
    lam = l0 + 0.5
    Fc = 40 / lam**2
    z0, zc = r0 - 1, Fc / (1 - Fc)
    assert np.all(zc < z0)
    eta = 3.6 * (np.arcsinh(np.sqrt(z0)) - np.arcsinh(np.sqrt(zc)))
    return 3 / np.sqrt(r0 * (r0 - 1)) * np.exp(-eta * lam) / (1 - np.exp(-eta)) * (1 + 1e-9)


def powers(r):
    """S(w) + w/F for the comparison function summed over all l >= 0: sum_m tau_m(r) w^(-m) + remainder, m = 5, 7, 9.

    The coefficients of w^(-1) and w^(-3) vanish identically (first_orders_cancel). Keys ("r", m): bounds of remainders.
    """
    s_ = 1 / r
    a = (1 - s_) * s_ * s_
    tau = {}
    for j, m, q in TERMS:
        C = ev(q, s_) * ipow(s_, 2 + 2 * j)
        qq = j + m + 0.5
        parts = {2 * j + 1: C / 24.0, 2 * j + 3: C * a * qq * (7.0 * 6 / 5760), 2 * j + 5: C * a * a * (qq * (qq + 1) / 2) * (31.0 * 120 / 967680)}
        for n, x in parts.items():
            if n > 3:
                tau[n] = tau[n] + x if n in tau else x
        for i, nn in sixth(Fr(2 * (j + m) + 1, 2)).items():
            key = ("r", 2 * j + 5)
            tau[key] = tau.get(key, 0.0) + C.up() * a.up() ** 2 * float(nn) / (2 * qq + 11 - i) * 3.4e-5
    return tau


def first_orders_cancel():
    """The coefficients of 1/w and 1/w^3 in S(w) + w/F vanish: two identities between polynomials in s."""
    one, three = Poly({}), Poly({})
    for j, m, q in TERMS:
        b = Poly({(k, 0, 0): v for k, v in q.items()})
        if j == 0:  # times F/s^2 and F/s^4
            one, three = one + F * Fr(1, 24), three + F * F * Fr(1, 2) * Fr(42, 5760)
        if j == 1:
            one, three = one + b * Fr(1, 2 * m + 1), three + F * b * Fr(1, 24)
        if j == 2:
            three = three + b * Fr(1, 2 * m + 3)
    return not one.d and not three.d


if __name__ == "__main__":
    import time

    t0 = time.time()
    print("must be negative, and |A1|, |A2|:", check(), "cancellation:", first_orders_cancel(), f"{time.time()-t0:.1f} s", "terms", [(j, m) for j, m, _ in TERMS])
    print({k: str(v) for k, v in A1.d.items()})
