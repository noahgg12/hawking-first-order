"""Radial modes and the local square of a massless scalar field on Schwarzschild. Units 2M = 1.

Mode equation: -psi'' + V_l psi = k^2 psi in x = r + log(r-1), V_l = F (l(l+1)/r^2 + 1/r^3), F = 1 - 1/r.
psi_in: e^{-ikx} + R e^{ikx} at x -> +inf, T e^{-ikx} at the horizon.   psi_up: T e^{ikx} at x -> +inf.
"""

import numpy as np
from scipy.integrate import solve_ivp

PI = np.pi
PAGE = 1 / (192 * PI**2)  # square of a thermal field at temperature 1/(4 pi)


def tortoise(r):
    return r + np.log(r - 1)


def horizon_series(k, l, z, terms=40):  # noqa: E741
    """f = e^{-ikx} sum a_n z^n, z = r-1, normalized to a_0 = 1; returns the sum and its z-derivative.

    With psi = e^{-ikx} h: F h'' + (1/r^2 - 2ik) h' - (l(l+1)/r^2 + 1/r^3) h = 0. Multiplied by r^3:
    z (1+z)^2 h'' + ((1+z) - 2ik (1+z)^3) h' - (l(l+1)(1+z) + 1) h = 0.
    """
    L = l * (l + 1)
    c = -2j * k
    a = [1.0 + 0j]
    for n in range(terms):
        def A(j):
            return a[j] if 0 <= j <= n else 0.0
        # coefficient of z^n
        s = 2 * n * (n - 1) * A(n) + (n - 1) * (n - 2) * A(n - 1)  # z(1+2z+z^2) h''
        s += n * A(n) + c * (3 * n * A(n) + 3 * (n - 1) * A(n - 1) + (n - 2) * A(n - 2))
        s -= (L + 1) * A(n) + L * A(n - 1)
        a.append(-s / ((n + 1) * n + (n + 1) * (1 + c)))
    a = np.array(a)
    n = np.arange(terms + 1)
    return np.sum(a * z**n), np.sum(n[1:] * a[1:] * z ** (n[1:] - 1))


def infinity_series(k, l, r, terms=60):  # noqa: E741
    """g = e^{ikx} sum b_n r^{-n}, b_0 = 1 (asymptotic, cut at the smallest term); returns the sum and its r-derivative.

    psi = e^{ikx} h: F h'' + (1/r^2 + 2ik) h' - (l(l+1)/r^2 + 1/r^3) h = 0.
    """
    L = l * (l + 1)
    b = [1.0 + 0j]
    val, der, last = 1.0 + 0j, 0j, np.inf
    for n in range(1, terms):
        # coefficient of r^{-n-1}: -2ik n b_n + (n-1)n b_{n-1} - L b_{n-1} - [(n-2)(n-1) + (n-2) + 1] b_{n-2}
        prev = b[n - 2] if n >= 2 else 0.0
        bn = (((n - 1) * n - L) * b[n - 1] - ((n - 2) * (n - 1) + (n - 2) + 1) * prev) / (2j * k * n)
        term = bn * r ** (-n)
        if abs(term) > last and n > l + 2:
            break
        b.append(bn)
        last = abs(term)
        val += term
        der += -n * bn * r ** (-n - 1)
        if last < 1e-17:
            break
    return val, der, last


def jets(r, order):
    """Taylor coefficients in x of r(x), F and the two parts of V: V_l = L * a + b, at the points r."""
    r = np.asarray(r, float)
    R = np.zeros((order + 1,) + r.shape)
    R[0] = r
    inv = np.zeros_like(R)
    inv[0] = 1 / r
    for n in range(order):  # r' = 1 - 1/r
        R[n + 1] = ((1.0 if n == 0 else 0.0) - inv[n]) / (n + 1)
        inv[n + 1] = -sum(R[j] * inv[n + 1 - j] for j in range(1, n + 2)) / r
    F = -inv
    F[0] += 1
    i2 = mul(inv, inv)
    a = mul(F, i2)
    return a, mul(a, inv)


def mul(a, b):
    return np.array([sum(a[j] * b[n - j] for j in range(n + 1)) for n in range(len(a))])


def power(a, p):
    """a^p for Taylor series."""
    out = np.zeros_like(a)
    out[0] = a[0] ** p
    for n in range(1, len(a)):
        out[n] = sum((p * j - (n - j)) * a[j] * out[n - j] for j in range(1, n + 1)) / (n * a[0])
    return out


def local_green(W, rounds):
    """gamma = psi_1 psi_2 / Wronskian for psi'' = W psi, from 4 W gamma^2 = 1 + 2 gamma gamma'' - gamma'^2.

    W: Taylor coefficients in x, order >= 2 * rounds. Returns value and derivative.
    """
    iW = power(W, -1.0) / 4
    g = power(iW, 0.5)
    for _ in range(rounds):
        n = len(g) - 2
        d1 = np.array([(j + 1) * g[j + 1] for j in range(n)])
        d2 = np.array([(j + 1) * (j + 2) * g[j + 2] for j in range(n)])
        rhs = 2 * mul(g[:n], d2) - mul(d1, d1)
        rhs[0] += 1
        g = power(mul(iW[:n], rhs), 0.5)
    return g[0], g[1]


class Mode:
    """Both solutions for one (k, l), with dense output in x."""

    def __init__(self, k, l, rmin=1.02, tol=1e-11, phase=True):  # noqa: E741
        """phase=False starts closer in and gives psi_in and psi_up only up to a constant phase."""
        self.k, self.l = k, l
        z = rmin - 1
        h, dh = horizon_series(k, l, z)
        x0 = tortoise(rmin)
        F = 1 - 1 / rmin
        ph = np.exp(-1j * k * x0)
        f0, f1 = ph * h, ph * (F * dh - 1j * k * h)
        rmax = max(60.0, 3 * (l + 1) ** 2 / k, 25 / k) if phase else max(25.0, 4 * (l + 1) / k, 30 / k)
        self.x0, self.x1, self.rmax = x0, tortoise(rmax), rmax
        L = l * (l + 1)
        if phase:
            g, dg, self.tail = infinity_series(k, l, rmax)
            F = 1 - 1 / rmax
            ph = np.exp(1j * k * self.x1)
            g0, g1 = ph * g, ph * (F * dg + 1j * k * g)
        else:  # |g|^2 = 2k gamma solves the same equation with W -> -W and the sign of the derivative terms changed
            a, b = jets(np.array([rmax]), 13)
            W = (L * a + b).astype(complex)
            W[0] -= k * k
            y, dy = local_green(W, 6)
            m, dm = 2 * k * abs(y[0]), 2 * k * (dy[0] / y[0]).real * abs(y[0])
            g0, g1, self.tail = np.sqrt(m) + 0j, np.sqrt(m) * (1j * k / m + dm / (2 * m)), 0.0

        def rhs(x, y):  # y = psi, psi', r
            r = y[4]
            F = 1 - 1 / r
            q = F * (L / r**2 + 1 / r**3) - k * k
            return [y[2], y[3], q * y[0], q * y[1], F]

        kw = dict(method="DOP853", rtol=tol, atol=1e-30, dense_output=True)
        a = solve_ivp(rhs, (x0, self.x1), [f0.real, f0.imag, f1.real, f1.imag, rmin], **kw)
        ea = a.y[:, -1]
        fa, fb = ea[0] + 1j * ea[1], ea[2] + 1j * ea[3]
        W = fa * g1 - fb * g0  # f = (1/T) e^{-ikx} + ..., g = e^{ikx}: W = 2ik/T
        self.T = 2j * k / W
        # psi_up = T g, integrated inward from the far end
        b = solve_ivp(rhs, (self.x1, x0), [g0.real, g0.imag, g1.real, g1.imag, rmax], **kw)
        self.fsol, self.gsol = a.sol, b.sol
        wc = fa * np.conj(g1) - fb * np.conj(g0)  # f = c e^{-ikx} + d e^{ikx}: d = R/T
        self.R = self.T * wc / (-2j * k)

    def psi(self, x):
        """psi_in, psi_up and r on the points x inside the integration range."""
        a, b = self.fsol(x), self.gsol(x)
        return self.T * (a[0] + 1j * a[1]), self.T * (b[0] + 1j * b[1]), a[4]


if __name__ == "__main__":
    for l in (0, 1, 2, 3):  # noqa: E741
        for k in (0.02, 0.2, 0.6, 1.5):
            m = Mode(k, l)
            print(l, k, f"Gamma {abs(m.T)**2:.8g}  |T|^2+|R|^2-1 = {abs(m.T)**2+abs(m.R)**2-1:.1e}  Gamma/(4k^2) = {abs(m.T)**2/4/k**2:.4g} tail {m.tail:.0e}")
