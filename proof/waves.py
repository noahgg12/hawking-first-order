"""Solutions of the radial wave equation with proven error bounds. Units 2M = 1, z = r - 1.

phi = psi/r obeys z^2 (1+z) phi'' + z (1+2z) phi' + (kap (1+z)^3 - L z) phi = 0, L = l(l+1), kap = k^2 (or -omega^2).
State: (phi, chi) with chi = z phi_z. A panel is |z - c| <= h with h <= c/5; tau = (z-c)/h.
"""

import numpy as np

from balls import UP, U, Ball, ball, dot

ABS = np.abs


def growth(c, h, kap, L):
    """sigma and a bound E: max(sigma |phi|, |chi|) grows at most by e^E from c to any complex point with |z-c| <= 4h."""
    k2 = kap.up()
    z, r = ABS(c), ABS(1 + c)
    sig = np.sqrt(k2 * r**2 + L * z / r) + 0.05
    E = 0.0
    for j in range(8):
        s = 4 * h * (j + 1) / 8
        a, b = z - s, r - s
        E = E + (h / 2) * np.maximum(sig / a, 1 / b + (k2 * (r + s) ** 2 / a + L / b) / sig)
    return sig, E * (1 + 1e-12)


def series(c, h, kap, L):
    """Taylor coefficients in tau of phi and chi for the two solutions with (phi, chi) = (1, 0) and (0, 1) at c.

    Returns phi[n, 2, mode], chi[n, 2, mode], and bounds of the omitted tails for |tau| <= 1.
    """
    assert h <= ABS(c) / 5 * (1 + 1e-12)
    sig, E = growth(c, h, kap, L)
    N = int(np.ceil((np.max(E) + 41) / np.log(4)))
    cb, H = Ball(c), Ball(h)
    p0 = cb * cb * (1 + cb)
    g = [None, H / p0, H * H / p0, H * H * H / p0, H * H * H * H / p0, H * H * H * H * H / p0]
    p1, p2 = cb * (2 + 3 * cb), 1 + 3 * cb
    q0, q1 = cb * (1 + 2 * cb), 1 + 4 * cb
    s0 = kap * ((1 + cb) * (1 + cb) * (1 + cb)) - Ball(L) * cb
    s1 = 3 * kap * ((1 + cb) * (1 + cb)) - Ball(L)
    s2, s3 = 3 * kap * (1 + cb), kap
    G2, G3 = g[2], g[3]
    S0, S1, S2, S3 = s0 * G2, s1 * G3, s2 * g[4], s3 * g[5]
    n_mode = len(L)
    A = Ball(np.zeros((N + 2, 2, n_mode), np.result_type(kap.c, c)), np.zeros((N + 2, 2, n_mode)))
    A.c[0, 0] = 1.0
    x = H / cb
    A.c[1, 1], A.r[1, 1] = x.c, x.r
    get = lambda j: Ball(A.c[j], A.r[j])  # noqa: E731
    for n in range(N):
        t = ((p1 * (n * (n + 1.0)) + q0 * (n + 1.0)) * g[1]) * get(n + 1)
        t = t + ((p2 * (n * (n - 1.0)) + q1 * float(n)) * G2 + S0) * get(n)
        if n >= 1:
            t = t + (Ball((n - 1.0) * (n - 2.0) + 2 * (n - 1.0)) * G3 + S1) * get(n - 1)
        if n >= 2:
            t = t + S2 * get(n - 2)
        if n >= 3:
            t = t + S3 * get(n - 3)
        t = t / (-(n + 2.0) * (n + 1.0))
        A.c[n + 2], A.r[n + 2] = t.c, t.r
    n = np.arange(N + 1.0)[:, None, None]
    chi = Ball(A.c[1:], A.r[1:]) * (Ball(c) / h * (n + 1.0)) + Ball(A.c[:-1], A.r[:-1]) * n
    start = np.stack([sig, np.ones(n_mode)])
    top = start * np.exp(E) * 4.0 ** (-N) / 3 * (1 + 1e-10)
    return Ball(A.c[:-1], A.r[:-1]), chi, top / sig, top


def matrix(phi, chi, tp, tc, tau):
    """The 2x2 ball matrix that maps (phi, chi) at the center to tau; shape [2, 2, mode]."""
    V = (tau ** np.arange(phi.shape[0]))[None, :]
    a, b = dot(V, phi, tp), dot(V, chi, tc)
    return Ball(np.stack([a.c[0], b.c[0]]), np.stack([a.r[0], b.r[0]]))


def inverse(M, det):
    """Inverse of a 2x2 ball matrix whose determinant is known."""
    c = np.stack([np.stack([M.c[1, 1], -M.c[0, 1]]), np.stack([-M.c[1, 0], M.c[0, 0]])])
    r = np.stack([np.stack([M.r[1, 1], M.r[0, 1]]), np.stack([M.r[1, 0], M.r[0, 0]])])
    return Ball(c, r) / det


class State:
    """A set of vectors: y + Q e with |e_i| <= rho_i, where the first column of Q is the direction of y.

    y = (r phi, chi/w) with a weight w (exact numbers) chosen near the local wave number.
    """

    def __init__(self, y, err):
        """err: bounds for the two components of the error."""
        self.y = y
        v = self.frame()
        self.rho = np.stack([ABS(v[0]) * err[0] + ABS(v[1]) * err[1], ABS(v[1]) * err[0] + ABS(v[0]) * err[1]]) * (1 + 1e-13)
        self.lo = self.hi = self.ph = np.zeros(self.y.shape[1])  # ph: bound of the phase forgotten by free()

    def frame(self):
        n = np.sqrt(ABS(self.y[0]) ** 2 + ABS(self.y[1]) ** 2)
        return self.y / n

    def step(self, M):
        """Image under the ball matrix M[2, 2, mode]."""
        v = self.frame()
        y = np.stack([M.c[i, 0] * self.y[0] + M.c[i, 1] * self.y[1] for i in (0, 1)])
        d = [M[i, 0] * self.y[0] + M[i, 1] * self.y[1] - y[i] for i in (0, 1)]
        w = np.stack([-np.conj(v[1]), np.conj(v[0])])
        mv = [M[i, 0] * v[0] + M[i, 1] * v[1] for i in (0, 1)]
        mw = [M[i, 0] * w[0] + M[i, 1] * w[1] for i in (0, 1)]
        new = object.__new__(State)
        new.y, new.lo, new.hi, new.ph = y, self.lo, self.hi, self.ph
        V = new.frame()
        W = np.stack([-np.conj(V[1]), np.conj(V[0])])
        out = []
        for q in (V, W):
            a = [np.conj(q[0]) * x[0] + np.conj(q[1]) * x[1] for x in (mv, mw, d)]
            out.append((a[0].up() * self.rho[0] + a[1].up() * self.rho[1] + a[2].up()) * UP)
        s = 1e-14 * (out[0] + out[1])
        new.rho = np.stack([out[0] + s, out[1] + s])
        return new

    def log(self, x, dx):
        """The vector meant is e^m times the one stored, up to a phase, with m between lo and hi: add x to m, with an error dx."""
        self.lo = self.lo + x - dx - 4e-16 * ABS(self.lo + x)
        self.hi = self.hi + x + dx + 4e-16 * ABS(self.hi + x)

    def scale(self):
        """Multiply by a power of two (exact) so that the vector has length about one."""
        m = np.round(np.log2(np.sqrt(ABS(self.y[0]) ** 2 + ABS(self.y[1]) ** 2)))
        f = 2.0**-m
        self.y, self.rho = self.y * f, self.rho * f
        self.log(m * np.log(2), 1e-15 * ABS(m))
        return self

    def free(self):
        """Forget the normalization: replace the vector by the multiple whose component along y is exactly y."""
        q = self.rho[0] / (np.sqrt(ABS(self.y[0]) ** 2 + ABS(self.y[1]) ** 2) * (1 - 1e-13))
        ok = q < 0.5
        if ABS(self.hi).max() < np.inf:
            self.log(0.0, np.where(ok, -np.log1p(-np.minimum(q, 0.5)) * (1 + 1e-13), 0.0))
        self.ph = self.ph + np.where(ok, 1.05 * q, 0.0)  # arcsin q <= 1.05 q for q <= 1/2
        self.rho = np.where(ok, np.stack([0 * q, self.rho[1] / (1 - np.minimum(q, 0.5)) * (1 + 1e-13)]), self.rho)
        return self

    def pick(self, i):
        new = object.__new__(State)
        new.y, new.rho = self.y[:, i], self.rho[:, i]
        new.lo, new.hi, new.ph = self.lo[i], self.hi[i], self.ph[i]
        return new

    def balls(self):
        v = self.frame()
        a, b = ABS(v[0]), ABS(v[1])
        return Ball(self.y[0], (a * self.rho[0] + b * self.rho[1]) * (1 + 1e-13)), Ball(self.y[1], (b * self.rho[0] + a * self.rho[1]) * (1 + 1e-13))


def weight(z, kap, L):
    r, z = ABS(1 + z), ABS(z)
    return np.sqrt(ABS(kap.c) + L * z / r**3 + z / r**4 + 1e-30)


def scaled(M, za, wa, zb, wb):
    """Turn a matrix for (phi, chi) into one for (r phi, chi/w): from z = za to zb."""
    ra, rb = 1 + ball(za), 1 + ball(zb)
    c = [[M[0, 0] * rb / ra, M[0, 1] * rb * wa], [M[1, 0] / ra / Ball(wb), M[1, 1] * Ball(wa) / Ball(wb)]]
    one = np.ones(M.c.shape[2])
    return Ball(np.stack([np.stack([x.c * one for x in row]) for row in c]), np.stack([np.stack([x.r * one for x in row]) for row in c]))


class Panel:
    """One panel: transfer matrices between its edges and its center, and values at given nodes."""

    def __init__(self, za, zb, kap, L):
        self.c = 0.5 * (za + zb)
        self.h = max(abs(zb - self.c), abs(self.c - za))
        self.za, self.zb = za, zb
        self.phi, self.chi, self.tp, self.tc = series(self.c, self.h, kap, L)
        rc = 1 + ball(self.c)
        self.wa, self.wc, self.wb = (weight(z, kap, L) for z in (za, self.c, zb))
        A = matrix(self.phi, self.chi, self.tp, self.tc, (za - self.c) / self.h)
        B = matrix(self.phi, self.chi, self.tp, self.tc, (zb - self.c) / self.h)
        self.a2c = lambda: scaled(inverse(A, rc / (1 + ball(za))), za, self.wa, self.c, self.wc)
        self.b2c = lambda: scaled(inverse(B, rc / (1 + ball(zb))), zb, self.wb, self.c, self.wc)
        self.c2a = lambda: scaled(A, self.c, self.wc, za, self.wa)
        self.c2b = lambda: scaled(B, self.c, self.wc, zb, self.wb)

    def rightward(self, s):
        mid = s.step(self.a2c())
        return mid, mid.step(self.c2b())

    def leftward(self, s):
        mid = s.step(self.b2c())
        return mid, mid.step(self.c2a())

    def center(self, mid):
        """Balls for (phi, chi) at the center."""
        a, b = mid.balls()
        return a / (1 + ball(self.c)), b * Ball(self.wc)

    def psi(self, mid, tau):
        """psi = r phi at the nodes tau (exact numbers); shape [node, mode]."""
        p, q = self.center(mid)
        V = np.asarray(tau)[:, None] ** np.arange(self.phi.shape[0])
        b = dot(V, self.phi, self.tp)
        r = 1 + Ball(self.c) + Ball(self.h) * Ball(np.asarray(tau), 1.2e-15)
        return (Ball(b.c[:, 0], b.r[:, 0]) * p + Ball(b.c[:, 1], b.r[:, 1]) * q) * Ball(r.c[:, None], np.broadcast_to(r.r, r.c.shape)[:, None])

    def sup(self, mid, theta=2.5):
        """Bound of |psi| for complex |tau| <= theta."""
        p, q = self.center(mid)
        n = np.arange(self.phi.shape[0])
        t = theta ** n
        a = np.tensordot(t, self.phi.up(), (0, 0))
        tail = np.stack([self.tp[0], self.tp[1]]) * 3 * (theta / 4) ** len(n) * 4.0 ** (len(n) - 1) / (1 - theta / 4)
        return ((a[0] + tail[0]) * p.up() + (a[1] + tail[1]) * q.up()) * (1 + self.c + theta * self.h) * (1 + 1e-10)


def horizon(z0, ik, kap, L):
    """(phi, chi) at z0 for phi = z^ik sum a_n z^n, a_0 = 1. Here ik is a ball with ik^2 = -kap: -i k, or omega."""
    a = [Ball(np.ones_like(ik.c), np.zeros(len(L)))]
    s, d = a[0], Ball(np.zeros_like(ik.c), np.zeros(len(L)))
    kk = ik.up()
    kr = np.maximum(0, -np.real(ik.c) + ik.r)
    for n in range(1, 400):
        t = ((ik + (n - 1.0)) * (ik + float(n)) + 3 * kap - Ball(L)) * a[n - 1] * z0
        if n > 1:
            t = t + 3 * kap * a[n - 2] * z0 * z0
        if n > 2:
            t = t + kap * a[n - 3] * z0 * z0 * z0
        t = -t / (Ball(float(n)) * (2 * ik + float(n)))
        a.append(t)
        s, d = s + t, d + t * float(n)
        den = (n + 1) * (n + 1 - 2 * kr)
        q = (((n + 1 + kk) ** 2 + 3 * kk**2 + L) * z0 + 3 * kk**2 * z0**2 + kk**2 * z0**3) / den * (1 + 1e-12)  # decreases with n
        last = np.maximum(np.maximum(a[n].up(), a[n - 1].up()), a[max(n - 2, 0)].up())
        if n > 3 and np.all(den > 0) and np.all(q < 0.5) and np.all(last < 1e-18 * s.up()):
            break  # from here on each term is at most half of the largest of its three predecessors
    else:
        raise ArithmeticError("horizon series")
    tail = 8 * last
    s, d = Ball(s.c, s.r + tail), Ball(d.c, d.r + tail * 4 * (n + 2))
    return s, d + ik * s


def infinity(R, k, kr, L):
    """(phi, chi) at the complex radius R for the solution psi = e^{ikx} (1 + b_1/r + ...), without the factor e^{ikx}, |k' - k| <= kr.

    Partial sum plus a bound of the error. The error solves e_xx + 2ik e_x - V e = -residual, which is integrated along the
    ray r = R + t e^{i(pi/2 - arg k)}. It makes an angle below pi/2 with R, so |r|^2 >= |R|^2 + t^2.
    """
    ak, low = ABS(k) - kr, ABS(R) * (1 - 1e-14)
    assert np.all(ABS(np.pi / 2 - np.angle(k) - np.angle(R)) + np.arcsin(kr / ABS(k)) < 1.57)
    Phi = np.pi / 2
    ik2 = Ball(2j * k, 2 * kr)
    one = np.ones(len(k), complex)
    iR = 1 / Ball(R)
    b = [Ball(one, 0 * ak), Ball(-L * one, 0 * ak) / ik2 * iR]    # b[n] stands for b_n R^(-n)
    s, d = b[0] + b[1], b[1] * -1.0
    best, res = None, np.full(len(k), np.inf)
    old = np.seterr(over="ignore", invalid="ignore")  # terms far beyond the smallest one may overflow; they are not used
    expo = (L + 1 / low) * Phi / (low * ak) * (1 + 1e-9)
    for n in range(2, 60):
        c1 = b[n - 1] * Ball(n * (n - 1.0) - L) - b[n - 2] * iR * (n - 1.0) ** 2
        c2 = b[n - 1] * float(n) ** 2
        err = (c1.up() + c2.up() / low) * Phi / low * (1 + 1e-9)  # integral of the residual
        better = err < res
        now = [s.c, np.broadcast_to(s.r, R.shape), d.c, np.broadcast_to(d.r, R.shape)]
        best = [x.copy() for x in now] if best is None else [np.where(better, x, y) for x, y in zip(now, best)]
        res = np.where(better, err, res)
        b.append(c1 * iR / (ik2 * float(n)))
        s, d = s + b[n], d + b[n] * -float(n)
    np.seterr(**old)
    e = res / ak * np.exp(expo)
    assert np.all(np.isfinite(e))
    ex = res + e * expo * ak  # bound of the x-derivative of the error
    F = 1 - iR
    s = Ball(best[0], best[1] + e)
    psi_x = Ball(best[2], best[3]) * F * iR + Ball(1j * k, kr) * s
    psi_x = Ball(psi_x.c, psi_x.r + ex)
    return s * iR, psi_x - F * s * iR
