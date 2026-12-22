"""Vacuum part: q_B = -PAGE s^4/F + (1/4 pi^2) int_0^inf (S(w) + w/F) dw, on panels with r >= 2."""
import numpy as np
from balls import *
from euclid import modes, THETA
from highmodes import tail, tail_error, cut_error, powers, csqrt
from thermal import panel_r, circle, J
LC, MW = 24, 10          # degrees below LC are computed; nodes per frequency panel
WR = 0.24                # frequency panels are center * (1 +- WR), discs of radius 2.5 WR
PAGE = 1 / (192 * PI * PI)

def explicit(r, w, wr, lc):
    """All of S(w) + w/F except the degrees below lc."""
    F = 1 - 1 / r
    W = Ball(w, wr)
    return tail(r, W, lc) + W / F - csqrt(r * (r - 1)).inv() * lc

def job(a):
    """One frequency panel (center wc, half width wh, left end wl), on the r panels i0 <= j < m of edges[0..m]; ext continues edges."""
    edges, ext, i0, wc, wh, wl, J, LC = a
    m = len(edges) - 1
    x, gw, ne = gauss(MW)
    tau, _, nerr = gauss(J)
    w = np.repeat(wc + wh * x, LC); wr = wh * ne + 4 * U * w
    l = np.tile(np.arange(LC, dtype=float), MW)
    stop = np.full(len(w), edges[i0] * (1 - 1e-12))
    start = np.minimum(np.minimum(stop + 25 / w, stop * 10 ** (16 / (2 * l + 1))), ext[-1] * (1 - 1e-9))
    c, h, r = panel_r(edges[: i0 + 1], tau, nerr)
    cir = circle(c, h, 32)
    ra, rb = 1 + edges[:i0], 1 + edges[1 : i0 + 1]
    S, R, T = np.zeros((i0, J, MW)), np.zeros((i0, J, MW)), np.zeros((i0, MW))
    for j, want, G, sup in modes(ext, 0, w, wr, l, start, stop, tau):
        t = Ball(G.c.reshape(J, MW, LC), G.r.reshape(J, MW, LC)).sum(2)
        S[j], R[j], T[j] = t.c, t.r, sup.reshape(MW, LC).sum(1)
    W = wc + wh * x; Wr = wh * ne + 4 * U * W
    g = gw * Ball(wh, 4 * U * wh)
    f = ((Ball(S, R) + explicit(Ball(r.c[:, :, None], r.r[:, :, None]), W[None, None], Wr[None, None], float(LC))) * g).sum(2)
    ci = Ball(cir.c[:, :, None], np.broadcast_to(cir.r, cir.c.shape)[:, :, None])
    sup = ((explicit(ci, W[None, None], Wr[None, None], float(LC)).up().max(1) + T) * g.up()).sum(1)
    # quadrature in w: |g_l(w)| <= g_l(sqrt(Re w^2)) <= 1/(2 sqrt(Re w^2)), Re w^2 >= 0.14 wc^2 on the disc
    rho = 2.5 * wh
    ang = np.exp(1j * np.pi * np.arange(0, 25) / 24)      # upper half circle; the functions are real on the real axis
    rh = hull(ra, rb)
    M = explicit(Ball(rh.c[:, None], rh.r[:, None]), (wc + rho * ang)[None], rho * np.pi / 24 * 0.51 + 1e-15 * wc, float(LC)).up().max(1) + LC**2 * 1.35 / wc / ra**2
    err = gauss_error(1.0, MW, 2.5) * M * wh + (tail_error(ra, rb, wl, float(LC)) + cut_error(ra, float(LC))) * 2 * wh * (1 + 1e-9)
    return f.c, f.r, err, sup

def vacuum(edges, wmin, pool, J=J, LC=LC):
    m = len(edges) - 1
    q = (1 - WR) / (1 + WR)
    zm, z0 = edges[-1], edges[0]
    top = 33 / (1 + z0)
    nw = int(np.ceil(np.log(top / wmin) / -np.log(q)))
    we = top * q ** np.arange(nw + 1)            # descending edges
    wc, wh = 0.5 * (we[1:] + we[:-1]), 0.5 * (we[:-1] - we[1:]) * (1 + 1e-13)
    ra, rb = 1 + edges[:-1], 1 + edges[1:]
    # panel j uses the frequency panels a >= first[j]: we[first] >= 30/ra. first is increasing in j
    first = np.array([np.max(np.nonzero(we * r >= 30)[0]) for r in ra])
    ext = np.concatenate([edges, zm * (9 / 7) ** np.arange(1, 2 + int(np.log(max(50 / we[-1] / zm, 10)) / np.log(9 / 7)))])
    tau, _, nerr = gauss(J)
    c, h, r = panel_r(edges, tau, nerr)
    cir = circle(c, h, 32)
    tot = Ball(np.zeros(r.c.shape), np.zeros(r.c.shape)); err = np.zeros(m); sup = np.zeros(m)
    rh = hull(ra, rb)
    jobs = [(edges, ext, int(np.sum(first <= a)), wc[a], wh[a], we[a + 1], J, LC) for a in range(nw)]
    for (_, _, i, *_), (fc, fr, e, s) in zip(jobs, pool.map(job, jobs)):
        tot.c[:i] += fc; tot.r[:i] += fr + 1e-15 * np.abs(tot.c[:i]); err[:i] += e; sup[:i] += s
    w0 = we[-1]
    rr = rh
    lead = 1 / np.sqrt((1 - 1 / ra) * ra * ra)
    err += w0 * (LC**2 * np.log1p(1 / (ra - 1)) + LC * lead + w0 / (1 - 1 / ra) + tail(rr, hull(np.zeros(m), np.full(m, w0)), float(LC)).up() + tail_error(ra, rb, 0.0, float(LC)) + cut_error(ra, float(LC))) * (1 + 1e-9)
    # w > O = we[first]
    O = we[first]
    def rest(r, O):
        t = Ball(np.zeros_like(r.c), np.zeros(r.c.shape))
        for p, y in powers(r).items():
            k = p[1] if isinstance(p, tuple) else p
            z = O ** (1.0 - k) / (k - 1) * (1 + 1e-13)
            t = t + (Ball(np.zeros_like(r.c), y * z) if isinstance(p, tuple) else y * Ball(z, 1e-12 * z))
        return t
    ex = rest(r, O[:, None]); tot = tot + ex
    sup += rest(cir, O[:, None]).up().max(1)
    a_ = np.minimum((1 - 1 / ra) / ra**2, (1 - 1 / rb) / rb**2)
    err += 2.0 * (ra**-6 / (5 * (1 - 1 / ra)) * O**-4.0 / 4 + 0.24 * ra**-8 / np.sqrt(a_) * O**-5.0 / 5) * (1 + 1e-9)
    rc = np.maximum(np.sqrt(40) / O, 1.0)
    tort = lambda r: r + np.log(np.maximum(r - 1, 1e-300))
    dx = np.where(rc > 1, tort(ra) - np.maximum(tort(np.maximum(rc, 1.001)), -10), 1.0)
    da = np.arcsinh(np.sqrt(ra - 1)) - np.arcsinh(np.sqrt(rc - 1))
    err += np.where(rc > 1, 3.1 * lead * np.exp(-1.386 * O * dx - 1.386 * da) / (1.386 * dx) / (1 - np.exp(-2.77 * da)), 0.0)
    fac = 1 / (4 * PI * PI)
    s4 = lambda r: PAGE / (r * r * r * r * (1 - 1 / r))
    q = tot * fac - s4(r)
    return r, q, err * fac.hi(), sup * fac.hi() + s4(cir).up().max(1)


def crude(r, LC=8):
    """Bound of r^2 |q_B| at the radius r > 10^6. Frequencies below 30/r as in vacuum(), the others by the comparison function."""
    r0 = np.array([float(r)]); b = Ball(r0); w0 = 30 / r0
    F, lead = 1 - 1 / r0, 1 / np.sqrt(r0 * (r0 - 1))
    p = np.arange(100) / 100 * w0
    high = tail(Ball(np.full(100, r0[0])), hull(p, p + w0 / 100), float(LC)).up().mean()        # degrees >= LC, frequencies below w0
    v = w0 * (LC**2 / (r0 - 1) + LC * lead + w0 / F + high + tail_error(r0, r0, 0.0, float(LC)) + cut_error(r0, float(LC)))
    for p, y in powers(b).items():
        k = p[1] if isinstance(p, tuple) else p
        v = v + (y if isinstance(p, tuple) else y.up()) * w0 ** (1.0 - k) / (k - 1)
    v = v + 2.0 * (r0**-6 / (5 * F) * w0**-4.0 / 4 + 0.24 * r0**-7 / np.sqrt(F) * w0**-5.0 / 5) * 1.001 + 0.01 * lead * w0  # the last term: boundary terms at eps = 1/40
    return ((v / (4 * np.pi**2) + PAGE.hi() / (r0**4 * F)) * r0**2 * (1 + 1e-9))[0]
