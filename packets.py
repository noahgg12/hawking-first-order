"""Degree 0, wave packets f(u) = exp(-u^2/(2 s^2)): the first-order terms from the spacetime integrals of the paper.

two-point   w2 = 2 Im int U Fhat^2 dt dx,  against the spectral formula (1/4 pi) int |f~|^2 |k| dGamma nu dk
four-point  w4 = (1/2 pi) Im int F r^-2 Fhat^4 dt dx = connected part of <N(f)^4> per unit lambda
usage: packets.py [width] [frequencies] [window]
"""

import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from modes import PI, Mode, infinity_series
from size import CURVE, change, grid
from square import radius


def g_job(args):
    """g_k and g_{-k} of the paper on the points xs, and Gamma."""
    k, xs = args
    m = Mode(k, 0, rmin=1.0005)
    near, far = xs < m.x0, xs > m.x1
    ins = ~near & ~far
    a, b = np.empty(len(xs), complex), np.empty(len(xs), complex)
    e = np.exp(-1j * k * xs[near])
    a[near], b[near] = m.T * e, np.conj(e) - np.conj(m.R) * m.T / np.conj(m.T) * e
    a[ins], b[ins], _ = m.psi(xs[ins])
    g = np.array([np.exp(1j * k * x) * infinity_series(k, 0, radius(np.array([x]))[1][0])[0] for x in xs[far]])
    a[far], b[far] = np.conj(g) + m.R * g, m.T * g
    n = 1 / (1 - np.exp(-4 * PI * k))
    return n * m.T * np.conj(b) + m.R * np.conj(a), (1 - n) * np.conj(m.T) * b, abs(m.T) ** 2


def d_job(k):
    return 0.5 * change(k, 0, CURVE)[1]


def time_job(args):
    """int Im Fhat^2 dt and int Im Fhat^4 dt at the points xs."""
    xs, P, M, k, wf, s, win = args
    dt, out = 0.12 * s, []
    for j, c in enumerate(abs(xs)):
        L = win * s
        t = np.arange(-c - L, c + L, dt) if c < 2 * L else np.concatenate([np.arange(-c - L, -c + 2 * L, dt), np.arange(c - 2 * L, c + L, dt)])
        E = np.exp(1j * np.outer(t, k))
        F = -1j / (4 * PI) * (E @ (wf * P[:, j]) + np.conj(E) @ (wf * M[:, j]))
        out.append((np.sum((F**2).imag) * dt, np.sum((F**4).imag) * dt))
    return out


def packet(pool, s, nk=240, win=14.0):
    y, w = np.polynomial.legendre.leggauss(8)
    e = np.concatenate([np.arange(-24, 40, 1.0), np.geomspace(40, 1500, 50)])
    h = np.diff(e) / 2
    xs, wx = ((e[:-1] + h)[:, None] + h[:, None] * y).ravel(), (h[:, None] * w).ravel()
    z, r = radius(xs)
    mu = z / r**3  # F / r^2
    k, wk = grid(nk, 7.5 / s)
    out = list(pool.map(g_job, [(q, xs) for q in k], chunksize=4))
    P, M, G = np.array([o[0] for o in out]), np.array([o[1] for o in out]), np.array([o[2] for o in out])
    ft = s * np.sqrt(2 * PI) * np.exp(-((k * s) ** 2) / 2)
    parts = [np.arange(i, len(xs), 40) for i in range(40)]
    res = np.zeros((len(xs), 2))
    for i, v in zip(parts, pool.map(time_job, [(xs[i], P[:, i], M[:, i], k, wk * ft, s, win) for i in parts])):
        res[i] = v
    w2 = np.sum(wx * mu * CURVE(1 / r) * res[:, 0])
    w4 = np.sum(wx * mu * res[:, 1]) / (2 * PI)
    nu = 1 / np.expm1(4 * PI * k)
    var = np.sum(wk * k * ft**2 * (1 + 2 * nu * G)) / (4 * PI)
    spec = 2 * np.sum(wk * ft**2 * k * np.array(list(pool.map(d_job, k, chunksize=4))) * nu) / (4 * PI)
    print(f"   s = {s}, {nk} frequencies, window {win:.0f} s: variance {var:.5f}; w2 {w2:.5e}, spectral formula {spec:.5e}; w4 {w4:.4e}, over variance^2 {w4/var**2:.4e}", flush=True)
    return var, w2, spec, w4


if __name__ == "__main__":
    a = sys.argv[1:]
    with ProcessPoolExecutor(10) as pool:
        packet(pool, float(a[0]) if a else 3.0, int(a[1]) if len(a) > 1 else 240, float(a[2]) if len(a) > 2 else 14.0)
