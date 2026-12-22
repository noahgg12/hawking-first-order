"""Real frequencies: emission rates and the functions S_in, S_up, K of r, with proven errors."""
import numpy as np
from balls import *
from waves import Panel, State, horizon, infinity, weight
from euclid import THETA
from thermal import J
MK, NB, TK = 16, 72, 1.6     # nodes per k panel, balls on the circle of radius TK * half width

def k_panels(kmin, kmax, wmax):
    """Panels (center, half width) with half width <= center/5 and <= wmax."""
    out, hi = [], kmax
    while hi > kmin:
        c = max(hi / 1.2, hi - wmax)
        out.append((c, hi - c)); hi = c - (hi - c)
    return out

def nu_range(k, r):
    a = 4 * np.pi * (k + r) * (1 + 1e-15); b = 4 * np.pi * (k - r) * (1 - 1e-15)
    hi, lo = 1 / np.expm1(b) * (1 + 1e-14), 1 / np.expm1(a) * (1 - 1e-14)
    return hull(lo, hi)

def job(a):
    """Contribution of one k panel to everything, on the r panels j0..len(edges)-2 and for l = 0..lmax."""
    edges, j0, lmax, kc, kw, tau = a
    nl = lmax + 1
    x, gw, ne = gauss(MK)
    rho = TK * kw
    th = 2 * np.pi * (np.arange(NB) + 0.5) / NB
    k = np.concatenate([kc + kw * x, kc + rho * np.exp(1j * th)])
    kr = np.concatenate([np.full(MK, kw * ne) + 2 * U * kc, np.full(NB, rho * np.pi / NB * 1.0001)])
    nk = MK + NB
    k, kr, l = np.repeat(k, nl), np.repeat(kr, nl), np.tile(np.arange(nl, dtype=float), nk)
    L = l * (l + 1)
    ik = Ball(-1j * k, kr)
    kap = -(ik * ik)
    real = np.arange(len(k)) < MK * nl
    n = len(edges) - 1
    # psi_up/T from infinity, down the ray r = 1 + edges[-1] + i t to the last edge
    ze = edges[-1]
    t = [(30.0 + lmax * nl / 3) / (kc - kw)]
    while t[-1] > 0:
        d = min(abs(ze + 1j * t[-1]) / 4.5, 1.2 / kc)
        t.append(t[-1] - d if t[-1] > 1.3 * d else 0.0)
    path = ze + 1j * np.array(t)
    R = np.full(len(k), 1 + path[0])
    p, q = infinity(R, k, kr, L)
    wt = weight(path[0], kap, L)
    y0, y1 = p * R, q / Ball(wt)
    f = State(np.stack([y0.c, y1.c]), [y0.r, y1.r])
    xR = R + np.log(R - 1)
    f.log(-np.imag(k * xR), (np.where(real, 0.0, kr) + 2e-15 * np.abs(k) + kw * ne) * np.abs(xR))
    f.scale().free()
    for a, b in zip(path, path[1:]):
        _, f = Panel(a, b, kap, L).rightward(f)
        f.scale().free()
    mids = []
    PP = []
    for j in range(n - 1, -1, -1):
        P = Panel(edges[j], edges[j + 1], kap, L)
        mid, f = P.leftward(f)
        f.scale().free()
        mids.append(mid.free()); PP.append(P)
    mids.reverse(); PP.reverse()
    # psi_in/T from the horizon; the Wronskian at the panel jw
    u, us = None, []
    for j in range(n):
        P = PP[j]
        if P.c < 0.3:
            a_, b_ = horizon(P.c, ik, kap, L)
            y0, y1 = a_ * (1 + ball(P.c)), b_ / Ball(P.wc)
            m = State(np.stack([y0.c, y1.c]), [y0.r, y1.r])
            lx = 1 + np.log(P.c)
            m.log(np.imag(k) * lx, np.where(real, 0.0, kr) * abs(lx) + 1e-15 * abs(lx))
            m.free()
            u = m.step(P.c2b()); u.scale().free()
        else:
            m, u = P.rightward(u)
            m.free(); u.scale().free()
        us.append(m)
    def wron(j):
        p1, q1 = PP[j].center(us[j]); p2, q2 = PP[j].center(mids[j])
        return (p1 * q2 - q1 * p2) * (1 + ball(PP[j].c))
    lgW, lgWu = np.full(len(k), -np.inf), np.full(len(k), np.inf)     # bounds of log |W|; W does not depend on r
    for j in range(n):
        if j == n - 1 or PP[j].c > 0.25 and j % 2 == 0:
            W = wron(j)
            lgW = np.maximum(lgW, np.where(W.low() > 0, np.log(np.maximum(W.low(), 1e-300)), -np.inf) + us[j].lo + mids[j].lo - 1e-13)
            lgWu = np.minimum(lgWu, np.log(W.up()) + us[j].hi + mids[j].hi + 1e-13)
    assert np.all(lgW > -np.inf), (kc, kw, np.nonzero(~np.isfinite(lgW))[0][:5])
    twok = np.log(2 * (np.abs(k) + kr)) + 1e-13
    twokl = np.log(2 * (np.abs(k) - kr)) - 1e-13
    lT, lTl = twok - lgW, twokl - lgWu                    # bounds of log |T|
    ir, ic = np.nonzero(real)[0], np.nonzero(~real)[0]
    sh = (MK, nl)
    kn, krn = k[ir].real, kr[ir]
    Gam = hull(np.exp(2 * lTl[ir]) * (1 - 1e-13), np.exp(2 * lT[ir]) * (1 + 1e-13))
    nu = nu_range(kn, krn)
    g = gw * Ball(kw, 4 * U * kw)
    g = Ball(np.repeat(g.c, nl), np.repeat(g.r, nl))
    kb = Ball(kn, krn)
    # disc bounds
    numax = 1 / np.expm1(4 * np.pi * (kc - rho) * (1 - 1e-12)) * (1 + 1e-12)
    ikmax = 1 / (kc - rho) * (1 + 1e-12)
    lTc = lT[ic].reshape(NB, nl).max(0)
    qe = gauss_error(1.0, MK, TK) * kw * numax * (1 + 1e-12)
    deg = 2 * np.arange(nl) + 1.0
    def tot(z, e):      # sum over nodes, by degree
        z = Ball(z.c.reshape(*z.c.shape[:-1], *sh), np.broadcast_to(z.r, z.c.shape).reshape(*z.c.shape[:-1], *sh)).sum(-2)
        return Ball(z.c, z.r + e)
    out = {"L": tot(nu * kb * Gam * g, qe * (kc + rho) * np.exp(2 * lTc)), "N": tot(nu * Gam * g, qe * np.exp(2 * lTc))}
    out["C"] = tot(nu * Gam * g * (1 / kb), qe * ikmax * np.exp(2 * lTc))
    m = n - j0
    res = {x: (np.zeros((m, J, nl)), np.zeros((m, J, nl)), np.zeros((m, nl)), np.zeros((m, nl))) for x in ("in", "up", "KL", "KN")}
    for j in range(j0, n):
        P, mu, mf = PP[j], us[j], mids[j]
        pu, pf = P.psi(mu, tau), P.psi(mf, tau)          # up to phases and the factors exp(lo..hi)
        Wj = wron(j)
        i2 = 1 / kb
        lu, lf = [hull(np.exp(2 * (s.lo + 0.5 * x)[ir]), np.exp(2 * (s.hi + 0.5 * y)[ir]) * (1 + 1e-13)) for s, x, y in ((mu, 2 * lTl, 2 * lT), (mf, 2 * lTl, 2 * lT))]
        sq = lambda p: Ball(np.abs(p.c) ** 2, (2 * np.abs(p.c) * p.r + p.r**2 + 6 * U * np.abs(p.c) ** 2) * UP)
        A, B = sq(pu[:, ir]) * lu, sq(pf[:, ir]) * lf     # |psi_in|^2, |psi_up|^2
        C = (pu[:, ir] * pf[:, ir] * (2j * kb) / Wj[ir]).imag() * Gam
        # sup over the disc in k, for real r in the panel, and sup over the disc in r, for the nodes in k
        s1 = [np.log(P.sup(s, 1.0) + 1e-300) + s.hi for s in (mu, mf)]
        s2 = [np.log(P.sup(s, THETA) + 1e-300) + s.hi for s in (mu, mf)]
        cu, cf = [(s[ic] + lT[ic]).reshape(NB, nl).max(0) for s in s1]     # log sup |psi_in|, |psi_up| on the circle
        ru, rf = [np.exp(s[ir] + lT[ir]) for s in s2]
        for nm, z, lsup, rsup, wk, wm in (("in", A, 2 * cu, ru * ru, nu * i2, ikmax), ("up", B, 2 * cf, rf * rf, nu * i2, ikmax),
                                      ("KL", C, cu + cf + lTc, ru * rf * np.exp(lT[ir]), nu, 1.0), ("KN", C, cu + cf + lTc, ru * rf * np.exp(lT[ir]), nu * i2, ikmax)):
            t = tot(z * wk * g, 0.0)
            c, r, e, s = res[nm]
            c[j - j0], r[j - j0] = t.c, t.r
            e[j - j0] = qe * wm * np.exp(lsup)
            s[j - j0] = (rsup * (wk * g).up()).reshape(sh).sum(0) * (1 + 1e-12)
    # at the last node of the last panel (j = n-1): integrals of nu k^-a |psi_up|^2 and nu k^-a |psi_up|^4/Gamma, upper bounds
    P2 = B[-1]
    P4 = P2 * P2 / Gam
    for nm, z, wk, wm, ls in (("h1N", P4, nu * i2 * i2, ikmax**2, 4 * cf - 2 * lTc), ("h2N", P2, nu * i2, ikmax, 2 * cf), ("h1L", P4, nu * i2, ikmax, 4 * cf - 2 * lTc), ("h2L", P2, nu, 1.0, 2 * cf)):
        sl = (s1[1][ic] * 4 + lT[ic] * 2).reshape(NB, nl).max(0) if nm[1] == "1" else ls
        out[nm] = tot(z * wk * g, qe * wm * np.exp(sl)).hi()
    # weights
    pre = {"in": deg / (8 * np.pi**2), "up": deg / (8 * np.pi**2), "KL": deg / (2 * np.pi), "KN": deg / (2 * np.pi), "L": deg / (2 * np.pi), "N": deg / (2 * np.pi), "C": deg / (8 * np.pi**2)}
    for nm in ("L", "N", "C"): out[nm] = out[nm] * Ball(pre[nm], 1e-15 * pre[nm])
    for nm in res:
        c, r, e, s = res[nm]; w = pre[nm]
        out[nm] = (c * w, (r * w + 1e-15 * np.abs(c * w)) * UP, e * w * UP, s * w * UP)
    return out


def zero_free(a):
    """No zero of the Wronskian W(k), l = 0..lmax, in the box ka <= Re k <= kb, -min(slope Re k, deep) <= Im k <= 0.

    W is computed on balls that cover the boundary. Up to an explicit factor exp(i k x_0) without zeros, its argument stays within
    eps < pi/2 of the argument at the center of each ball, so the winding number is the sum of the wrapped differences.
    """
    ka, kb, lmax, step, slope, deep = a
    nl = lmax + 1
    dep = lambda k: np.minimum(slope * k, deep)
    corner = [ka, ka - 1j * dep(ka)] + ([deep / slope - 1j * deep] if slope * ka < deep < slope * kb else []) + [kb - 1j * dep(kb), kb, ka]
    pts, rad = [], []
    for p, q in zip(corner, corner[1:]):
        m = int(np.ceil(abs(q - p) / (2 * step * ka)))
        pts += list(p + (q - p) * (np.arange(m) + 0.5) / m); rad += [abs(q - p) / (2 * m) * (1 + 1e-9)] * m
    nk = len(pts)
    k, kr, l = np.repeat(np.array(pts), nl), np.repeat(np.array(rad), nl), np.tile(np.arange(nl, dtype=float), nk)
    L = l * (l + 1)
    ik = Ball(-1j * k, kr)
    kap = -(ik * ik)
    ze = 0.45                                                     # W is taken here
    t = [(12.0 + 2.2 * lmax) / ka]
    while t[-1] > 0:
        d = min(abs(ze + 1j * t[-1]) / 4.5, 0.8 / kb)
        t.append(t[-1] - d if t[-1] > 1.3 * d else 0.0)
    path = ze + 1j * np.array(t)
    p, q = infinity(np.full(len(k), 1 + path[0]), k, kr, L)
    y0, y1 = p * (1 + path[0]), q / Ball(weight(path[0], kap, L))
    f = State(np.stack([y0.c, y1.c]), [y0.r, y1.r]).free()
    for x, y in zip(path, path[1:]):
        _, f = Panel(x, y, kap, L).rightward(f)
        f.scale().free()
    p1, q1 = horizon(0.25, ik, kap, L)
    y0, y1 = p1 * 1.25, q1 / Ball(weight(0.25, kap, L))
    u = State(np.stack([y0.c, y1.c]), [y0.r, y1.r]).free()
    for x, y in ((0.25, 0.33), (0.33, 0.45)):
        _, u = Panel(x, y, kap, L).rightward(u)
        u.scale().free()
    a, b = u.balls(); c, d = f.balls()                            # (r phi, chi/w) with the same weight: W up to a positive factor
    W = a * d - b * c
    eps = np.arcsin(np.minimum(W.r / np.abs(W.c), 1.0)) + u.ph + f.ph + 1e-12
    ang = np.angle(W.c).reshape(nk, nl)
    turns = np.angle(np.exp(1j * (np.roll(ang, -1, 0) - ang))).sum(0) / (2 * np.pi)
    if eps.max() >= np.pi / 2:                                    # the balls are too large: smaller ones
        assert step > 5e-4
        return zero_free((ka, kb, lmax, step / 2, slope, deep))
    return int(np.abs(np.rint(turns)).max()), eps.max()

def add(p, q):
    return {nm: tuple(a + b for a, b in zip(p[nm], q[nm])) if isinstance(p[nm], tuple) else p[nm] + q[nm] for nm in p}

def safe_job(a, depth=0):
    """job; a k panel on which an enclosure fails (the ball of the Wronskian contains 0) is cut into two halves."""
    try:
        return job(a)
    except AssertionError:
        if depth == 4: raise
        edges, j0, lmax, c, w, tau = a
        return add(safe_job((edges, j0, lmax, c - w / 2, w / 2, tau), depth + 1), safe_job((edges, j0, lmax, c + w / 2, w / 2, tau), depth + 1))

def run(pool, edges, j0, lmax, kmin, kmax, wmax):
    """Sum over all k panels: dictionary of balls and bounds."""
    tau = gauss(J)[0]
    kp = k_panels(kmin, kmax, wmax)
    tot = None
    for (c, w), o in zip(kp, pool.map(safe_job, [(edges, j0, lmax, c, w, tau) for c, w in kp])):
        # far tails: panel by panel the smaller of the two bounds
        R = 1 + 0.5 * (edges[-1] + edges[-2]) + 0.5 * (edges[-1] - edges[-2]) * tau[-1] * (1 - 1e-12)
        o = dict(o)
        for x in "LN":
            o["b" + x] = o["h2" + x]
            o["h" + x] = np.minimum(o.pop("h1" + x) / R**2, o.pop("h2" + x) / R) * (1 + 1e-12)
        tot = o if tot is None else add(tot, o)
    slack = 1 + 1e-13
    for nm in ("in", "up", "KL", "KN"):
        c, r, e, s = tot[nm]
        tot[nm] = (Ball(c, (r + 1e-14 * np.abs(c)) * slack), e * slack, s * slack)      # round-off of the sum over panels
    # the ends of the k range
    tot["kmin"], tot["kmax"] = kp[-1][0] - kp[-1][1], kp[0][0] + kp[0][1]
    return tot
