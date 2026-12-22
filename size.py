"""First-order change of the Hawking emission for the interaction lambda phi^4/24. Units 2M = 1, hbar = c = k_B = 1.

d Gamma_l / d lambda = (1/k) Im( conj(T) int U psi_in psi_up dx ),  U = F q_U / 2  (needs square.csv).
Checks: known luminosity of a scalar field, a potential whose effect was found by evolving a collapse in time, and
finite differences in the potential. Writes emission.csv.
"""

import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.interpolate import CubicSpline

from modes import PAGE, PI, Mode, horizon_series, tortoise

LMAX = 7
NEAR = 1e-5  # the integral starts at r = 1 + NEAR; the rest is estimated by the value there


def load():
    with open("square.csv") as f:
        rows = list(csv.DictReader(f))
    s, c = [], []
    for w in rows:
        if w["r"] == "inf":
            s.append(0.0)
            c.append(float(w["outgoing_thermal"]))
        else:
            r = float(w["r"])
            s.append(1 / r)
            c.append(r * r * float(w["unruh"]))
    i = np.argsort(s)
    return CubicSpline(np.array(s)[i], np.array(c)[i])


CURVE = None


def change(k, l, curve):  # noqa: E741
    """Gamma and its derivative for the potential F * curve(1/r) / r^2."""
    m = Mode(k, l, rmin=1 + NEAR)
    y, w = np.polynomial.legendre.leggauss(12)
    n = int(np.ceil((m.x1 - m.x0) * max(0.5, k / 1.5)))
    edges = np.linspace(m.x0, m.x1, min(n, 40000) + 1)
    h = np.diff(edges) / 2
    x = (edges[:-1] + h)[:, None] + h[:, None] * y
    a, b, r = m.psi(x.ravel())
    v = (1 - 1 / r) / r**2 * curve(1 / r)
    total = np.sum((h[:, None] * w).ravel() * v * a * b)
    a, b, _ = m.psi(np.array([m.x0]))
    total += NEAR * curve(1.0) * a[0] * b[0]
    c0, c1 = curve(0.0), curve(0.0, 1)
    X = m.rmax
    total += m.T * (c0 / X + c1 / (2 * X * X) + c0 * l * (l + 1) / (6 * k * k * X**3))
    # the oscillating part of psi_in psi_up beyond X, by two partial integrations
    a, b, _ = m.psi(np.array([m.x1]))
    wave = (1 - 1 / X) / X**2 * curve(1 / X) * (a[0] * b[0] - abs(b[0]) ** 2 / np.conj(m.T))
    total += 0.5j / k * (1 - 1j / (k * X)) * wave
    return abs(m.T) ** 2, (np.conj(m.T) * total).imag / k


def job(args):
    k, l, which = args  # noqa: E741
    curve = CURVE if which == "q" else FLAT
    return k, l, *change(k, l, curve)


FLAT = CubicSpline(np.linspace(0, 1, 5), np.ones(5))
CURVE = load()


def grid(n, top):
    y, w = np.polynomial.legendre.leggauss(n)
    y = 0.5 * (y + 1)
    return top * y**2, top * y * w


def main():
    k, wk = grid(72, 2.4)
    with ProcessPoolExecutor(10) as pool:
        res = list(pool.map(job, [(q, l, "q") for l in range(LMAX + 1) for q in k], chunksize=4))
        flat = list(pool.map(job, [(q, 0, "1") for q in k], chunksize=4))
    G = np.array([x[2] for x in res]).reshape(LMAX + 1, -1)
    dG = 0.5 * np.array([x[3] for x in res]).reshape(LMAX + 1, -1)  # U = F q_U / 2
    nu = 1 / np.expm1(4 * PI * k)
    deg = (2 * np.arange(LMAX + 1) + 1)[:, None]
    lum = (deg * G * k * nu * wk).sum(1) / (2 * PI)
    dlum = (deg * dG * k * nu * wk).sum(1) / (2 * PI)
    num = (deg * G * nu * wk).sum(1) / (2 * PI)
    dnum = (deg * dG * nu * wk).sum(1) / (2 * PI)
    print(f"   luminosity {lum.sum():.6e} = {lum.sum()/4:.5e} / M^2; quanta per unit time {num.sum():.6e} = {num.sum()/2:.5e} / M")
    print("   share by degree:", " ".join(f"{x/lum.sum():.5f}" for x in lum))
    print(f"   d ln(luminosity)/d lambda = {dlum.sum()/lum.sum():.6e}; d ln(number)/d lambda = {dnum.sum()/num.sum():.6e}")
    for l in range(4):  # noqa: E741
        print(f"   l = {l}: d ln L_l/d lambda = {dlum[l]/lum[l]:.5e};  d ln Gamma_l/d lambda at k near 0.05, 0.2, 0.5, 1:",
              " ".join(f"{np.interp(q, k, dG[l]/G[l]):.4e}" for q in (0.05, 0.2, 0.5, 1.0)))
    # the test potential F/r^2 and the wave packet of the collapse calculation (collapse.py)
    u = np.linspace(-3, 3, 4001)
    from collapse import bump
    B = np.array([np.trapezoid(bump(u) * np.cos(q * u), u) for q in k])
    d = np.array([x[3] for x in flat])
    print(f"   potential F/r^2, wave packet of the collapse test: {np.sum(wk * 2 * k * nu * B**2 * d) / PI:.5f} (collapse at T = 160: -0.03161)")
    with open("emission.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["k", "weight"] + [f"gamma_{l}" for l in range(LMAX + 1)] + [f"dgamma_{l}" for l in range(LMAX + 1)])
        for i in range(len(k)):
            w.writerow([f"{x:.8e}" for x in (k[i], wk[i], *G[:, i], *dG[:, i])])


if __name__ == "__main__":
    main()
