"""Collapse of a null shell, degree 0: a detector reading at late times, evolved on a grid. Units 2M = 1.

The reading is evolved backward from future null infinity through the exterior and across the shell into flat space, for the
potential V + eps F/r^2 at the orders 0, 1 and 2 in eps, and compared with the Unruh state. Used by size.py and check.py.
"""

import math

import numpy as np
from scipy.special import lambertw

PI = math.pi


def radius(x):
    """r - 1 and F = 1 - 1/r at x = r + log(r-1)."""
    x = np.asarray(x, float)
    w = lambertw(np.exp(np.minimum(x, 300) - 1)).real
    big = x > 300
    if np.any(big):
        g = np.where(big, x, 1.0)
        for _ in range(8):
            g = np.where(big, x - 1 - np.log(np.maximum(g, 1.0)), g)
        w = np.where(big, g, w)
    return w, w / (1 + w)


_X = np.arange(-60, 300.001, 0.005)
_W, _F = radius(_X)
_T3, _T2 = _F / (1 + _W) ** 3, _F / (1 + _W) ** 2


def potential(x, l):  # noqa: E741
    """V_l and F/r^2, from a table with step 0.005 for x < 300."""
    x = np.asarray(x, float)
    a, c = np.interp(x, _X, _T3), np.interp(x, _X, _T2)
    far = x > 299
    if np.any(far):
        w, f = radius(np.where(far, x, 299.0))
        a, c = np.where(far, f / (1 + w) ** 3, a), np.where(far, f / (1 + w) ** 2, c)
    low = x < -59
    if np.any(low):
        e = np.exp(np.minimum(x, 0) - 1)
        a, c = np.where(low, e, a), np.where(low, e, c)
    return l * (l + 1) * c + a, c


def stretched(start, stop, h, far, growth=1.04):
    """Decreasing grid: uniform with step h from start to stop, then growing steps down to -far."""
    n = round((start - stop) / h)
    g = list(start - h * np.arange(n + 1))
    step = h
    while g[-1] > -far:
        step *= growth
        g.append(g[-1] - step)
    return np.array(g)


def goursat(ug, vg, top, side, l, orders=1):  # noqa: E741
    """4 b_uv = -(V_l + eps F/r^2) b, solved toward decreasing u (index i) and v (index j).

    top = b on v = vg[0], side = b on u = ug[0]. Returns the orders eps^0, eps^1, ... on the grid.
    """
    nu, nv = len(ug), len(vg)
    b = np.zeros((orders, nu, nv))
    b[0, :, 0], b[0, 0, :] = top, side
    uc, vc = 0.5 * (ug[1:] + ug[:-1]), 0.5 * (vg[1:] + vg[:-1])
    du, dv = ug[:-1] - ug[1:], vg[:-1] - vg[1:]
    for s in range(2, nu + nv - 1):
        i = np.arange(max(1, s - nv + 1), min(nu, s))
        j = s - i
        V, U = potential(0.5 * (vc[j - 1] - uc[i - 1]), l)
        area = du[i - 1] * dv[j - 1] / 8
        a1, a2, a3 = b[:, i - 1, j], b[:, i, j - 1], b[:, i - 1, j - 1]
        new = a1 + a2 - a3 - area * V * (a1 + a2)
        if orders > 1:
            new[1:] -= area * U * (a1 + a2)[:-1]
        b[:, i, j] = new
    return b


def bump(u):
    out = np.zeros_like(u)
    m = np.abs(u) < 3
    out[m] = np.exp(1 - 1 / (1 - (u[m] / 3) ** 2))
    return out


def detector_wave(l, h, tmax, orders=1):  # noqa: E741
    """Backward wave of a reading centered at u = 0 on future null infinity."""
    ug = stretched(4.0, -(tmax + 40.0), h, 3e5)
    vg = -stretched(tmax, -40.0, h, 3e5)[::-1]  # decreasing from far to -tmax
    b = goursat(ug, vg, bump(ug), np.zeros(len(vg)), l, orders)
    return ug, vg, b


def log_matrix(edges, base):
    """Mean of log|a - b| over pairs of cells. Cells are given by edges relative to a base (0: horizon at -2, 1: v>0)."""
    lo, hi = edges[:, 0], edges[:, 1]  # offsets, lo < hi, exact positions are base + offset
    size, mid = hi - lo, 0.5 * (hi + lo)
    shift = np.where(base == 0, -2.0, 0.0)
    sep = (mid[:, None] - mid[None, :]) + (shift[:, None] - shift[None, :])
    tot = size[:, None] + size[None, :]
    near = np.abs(sep) < 30 * tot
    M = np.zeros_like(sep)
    M[~near] = np.log(np.abs(sep[~near]))
    i, j = np.nonzero(near)
    a, c = size[i], size[j]
    d = sep[i, j]
    s = np.maximum(a, c)
    a, c, d = a / s, c / s, d / s

    def G(x):
        y = np.abs(x)
        return np.where(y > 0, 0.5 * x * x * np.log(np.where(y > 0, y, 1)) - 0.75 * x * x, 0.0)

    # small partner cells: exact in one variable, midpoint in the other
    tiny = np.minimum(a, c) < 1e-4
    val = np.empty_like(d)
    big = np.maximum(a, c)

    def H(x):
        y = np.abs(x)
        return np.where(y > 0, x * np.log(np.where(y > 0, y, 1)) - x, 0.0)

    val[tiny] = ((H(d + big / 2) - H(d - big / 2)) / big)[tiny]
    f = ~tiny
    A, B, X = a[f] / 2, c[f] / 2, d[f]
    val[f] = (G(X + A + B) - G(X + A - B) - G(X - A + B) + G(X - A - B)) / (4 * A * B)
    M[i, j] = val + np.log(s)
    return M


class Collapse:
    """In-line of the null shell at v = 0: u_in = -2 r on the shell, horizon at u_in = -2."""

    def __init__(self, ushell, vline):
        # ushell increasing, vline increasing from 0
        w = radius(-ushell / 2)[0]
        off = -2 * w  # u_in + 2
        cells = [(off[k], off[k + 1]) for k in range(len(off) - 1)]
        base = [0] * len(cells)
        cells.append((off[-1], 2.0))
        base.append(0)
        cells += [(vline[k], vline[k + 1]) for k in range(len(vline) - 1)]
        base += [1] * (len(vline) - 1)
        self.n = len(off) - 1
        self.M = -log_matrix(np.array(cells), np.array(base)) / (4 * PI)

    def increments(self, shell, corner, line):
        """Increments of c: c = shell - corner on the shell part, -corner up to v = 0, -line after."""
        d = np.diff(np.concatenate([shell - corner, [-corner]]))
        e = -np.diff(line)
        return np.concatenate([d, e])


def first_job(args):
    h, tmax, times = args
    ug, vg, b = detector_wave(0, h, tmax, 3)
    out = []
    for T in times:
        j = np.argmin(abs(vg + T))
        assert abs(vg[j] + T) < 1e-9
        ushell = (ug + T)[::-1]
        vline = (vg[: j + 1] + T)[::-1]
        vline[0] = 0.0
        keep = ushell < T + 60
        C = Collapse(ushell[keep], vline)
        d = [2 * C.increments(b[n][::-1, j][keep], b[n][-1, j], b[n][-1, : j + 1][::-1]) for n in range(3)]
        Md = [C.M @ x for x in d]
        out.append((d[0] @ Md[0], 2 * d[0] @ Md[1], 2 * d[0] @ Md[2] + d[1] @ Md[1]))
    return h, np.array(out)


def gamma_part(args):
    """Transmission probability in degree 0 with potential V + eps F/r^2, by integration outward from the horizon."""
    from scipy.integrate import solve_ivp

    k, eps, x1 = args
    n = len(k)

    def rhs(x, y):
        V, U = potential(np.array([x]), 0)
        return np.concatenate([y[n:], (V[0] + eps * U[0] - k**2) * y[:n]])

    x0 = -32.0
    y0 = np.exp(-1j * k * x0)
    s = solve_ivp(rhs, (x0, x1), np.concatenate([y0, -1j * k * y0]), method="DOP853", rtol=1e-9, atol=1e-11, t_eval=[x1])
    p, q = s.y[:n, -1], s.y[n:, -1]
    V, U = potential(np.array([x1]), 0)
    kk = np.sqrt(k**2 - V[0] - eps * U[0])
    return 1 / abs(0.5 * (p + 1j * q / kk) * np.sqrt(kk / k)) ** 2


def stationary(pool):
    """Unruh values of the same reading at orders 0-2, from transmission probabilities."""
    u = np.linspace(-3, 3, 4001)
    grids = [(np.linspace(1e-3, 0.05, 25), 2e4), (np.linspace(0.05, 1, 200)[1:], 1500.0), (np.linspace(1, 4, 100)[1:], 300.0)]
    k = np.concatenate([g for g, _ in grids])
    e = 0.01
    g = list(pool.map(gamma_part, [(ks, eps, x1) for eps in (0.0, e, -e) for ks, x1 in grids]))
    g0, gp, gm = (np.concatenate(g[3 * i : 3 * i + 3]) for i in range(3))
    orders = [g0, (gp - gm) / (2 * e), (gp + gm - 2 * g0) / (2 * e * e)]
    B = np.trapezoid(bump(u)[None, :] * np.cos(k[:, None] * u[None, :]), u, axis=1)
    val = np.array([np.trapezoid(4 * k**2 * B**2 / (4 * PI * k) * 2 / np.expm1(4 * PI * k) * x, k) for x in orders])
    kk = np.linspace(1e-6, 60, 3001)
    B = np.array([np.trapezoid(bump(u) * np.cos(q * u), u) for q in kk])
    vac = np.trapezoid(kk * B**2 / PI, kk)
    val[0] += vac
    return val, vac


def first(pool):
    times = (4.0, 8.0, 20.0, 40.0, 80.0, 160.0)
    jobs = [pool.submit(first_job, (h, 160.0, ts)) for h in (0.4, 0.2) for ts in (times[:4], times[4:])]
    r = [j.result()[1] for j in jobs]
    coarse, fine = np.vstack(r[:2]), np.vstack(r[2:])
    val = (4 * fine - coarse) / 3
    err = np.max(abs(val - fine)[-1]) / 4
    lim, vac = stationary(pool)
    print(f"   vacuum value {vac:.5f}; stationary Unruh values, orders 0-2: {lim[0]:.5f} {lim[1]:.5f} {lim[2]:.5f}")
    for T, v in zip(times, val):
        print(f"   T = {T:4.0f}: {v[0]:.5f} {v[1]:.5f} {v[2]:.5f}")
    gap = abs(val - lim)
    print(f"   step error about {err:.0e}; distance to the Unruh value at T = 160:", " ".join(f"{x:.0e}" for x in gap[-1]))
    assert np.all(gap[-1] < 2 * err) and np.all(gap[-1, 1:] < 0.05 * gap[1, 1:])
    print("l. null-shell collapse: orders 1 and 2 in the potential converge to the stationary Unruh values")
