"""Hartle-Hawking square: D(r) = 2 sum_{n>=1} (S_n + n/(2F)), q_H = PAGE (1+s+s^2+s^3) + D/(16 pi^2), on panels in z = r - 1."""
import numpy as np
from balls import *
from euclid import modes, THETA
from highmodes import tail, tail_error, cut_error, powers, csqrt
N, CUT = 40, 22.0
J = 24  # Gauss nodes per panel in r

def panel_r(edges, tau, nerr):
    c = 0.5 * (edges[1:] + edges[:-1]); h = np.maximum(edges[1:] - c, c - edges[:-1])
    return c, h, Ball(1.0) + Ball(c[:, None]) + Ball(h[:, None]) * Ball(tau[None], nerr)

def circle(c, h, m=48):
    """Balls that cover the circles |z - c| = THETA h, as r = 1 + z: shape [panel, m]."""
    t = 2 * np.pi * np.arange(m) / m
    return Ball(1 + c[:, None] + THETA * h[:, None] * np.exp(1j * t)[None], THETA * h[:, None] * np.pi / m * 1.01 + 1e-15 * (1 + c[:, None]))

def lcut(edges):
    F = edges[:-1] / (1 + edges[:-1])
    return np.ceil(CUT / np.sqrt(F))

def job(a):
    n, edges, m, tau, nerr = a      # panels 0..m-1 are wanted
    lc = lcut(edges)[:m]
    l = np.arange(lc[0])
    stop = edges[np.searchsorted(-lc, -l, side="left") ]  # left end of the first panel with lc <= l
    w = np.full(len(l), n / 2.0)
    start = np.minimum(edges[-1] * (1 - 1e-12), np.minimum((40 / (l + 0.5)) ** 2, 80.0 / n + 4))
    S, R, T = np.zeros((m, len(tau))), np.zeros((m, len(tau))), np.zeros(m)
    for j, want, G, sup in modes(edges, 0, w, 0 * w, l, start, stop, tau):
        assert len(want) == lc[j]
        x = G.sum(1); S[j], R[j], T[j] = x.c, x.r, sup.sum()
    # the other degrees and the counterterms
    c, h, r = panel_r(edges[: m + 1], tau, nerr)
    t = explicit(r, n, lc)
    S, R = S + t.c, (R + t.r) * (1 + 1e-14) + 1e-15 * np.abs(S)
    return S, R, T + explicit(circle(c, h), n, lc).up().max(1)

def explicit(r, n, lc):
    return tail(r, Ball(np.full(r.c.shape, n / 2.0)), lc[:, None]) + (n / 2.0) / (1 - 1 / r) - csqrt(r * (r - 1)).inv() * lc[:, None]

def hartle_hawking(e, pool):
    m = len(e) - 1
    edges = np.concatenate([e, e[-1] * (9 / 7) ** np.arange(1, 20)])
    tau, wt, nerr = gauss(J)
    res = list(pool.map(job, [(n, edges, m, tau, nerr) for n in range(1, N + 1)]))
    lc = lcut(edges)[:m]
    c, h, r = panel_r(e, tau, nerr)
    cir = circle(c, h)
    def rest(r):
        P = powers(r)
        tot = Ball(np.zeros_like(r.c), np.zeros(r.c.shape))
        k = np.arange(N + 1, 20001.0)
        for p, x in P.items():
            q = p[1] if isinstance(p, tuple) else p
            z = 2.0**q * (np.sum(k**-q) * (1 + 1e-11) + 20000.0 ** (1 - q) / (q - 1))
            tot = tot + (Ball(0.0, x * z) if isinstance(p, tuple) else x * Ball(0.5 * z, 0.5 * z))
        return tot
    box = Ball(sum(x[0] for x in res), sum(x[1] for x in res) + 1e-14 * sum(np.abs(x[0]) for x in res))
    D = 2 * (box + rest(r))
    sup = 2 * (sum(x[2] for x in res) + rest(cir).up().max(1))
    r0, r1 = 1 + e[:-1], 1 + e[1:]
    err = sum(tail_error(r0, r1, n / 2.0, lc) + (cut_error(r0, lc) if n < 13 else 0) for n in range(1, N + 1))
    a = np.minimum((1 - 1 / r0) / r0**2, (1 - 1 / r1) / r1**2)
    err = err + 2.0 * (r0**-6 / (5 * (1 - 1 / r0)) * 32 / (4 * N**4) + 0.24 * r0**-8 / np.sqrt(a) * 64 / (5 * N**5))
    return e, tau, wt, r, D, 2 * err * (1 + 1e-9), sup
