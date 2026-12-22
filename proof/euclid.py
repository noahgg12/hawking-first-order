"""Low Euclidean modes on panels in z = r - 1, with proven errors: sums of (2l+1) g_l(w; r)/r^2 at Gauss nodes."""

import numpy as np

from balls import U, UP, Ball, ball
from waves import Panel, State, horizon, weight

THETA = 2.0  # the integrands in r are bounded on the discs |z - c| <= THETA h


def ratio_edges(z0, z1, q=9 / 7):
    n = int(np.ceil(np.log(z1 / z0) / np.log(q) - 1e-9))
    return z0 * (z1 / z0) ** (np.arange(n + 1) / n)


def modes(edges, first, w, wr, l, start, stop, tau):
    """Yield (panel index, active modes, G, sup): G[node, mode] encloses (2l+1) g_l / r^2 at the nodes tau of the panel.

    w, wr: frequencies (balls). Mode i is wanted on the panels with left end below stop[i]; its decaying solution is started
    at the first edge above start[i] with -psi'/psi between w and sqrt(w^2 + sup V). Panels with index < first are not wanted.
    """
    L = l * (l + 1.0)
    W = Ball(w, wr)
    kap = -(W * W)
    n = len(edges) - 1
    # decaying solution, from the outside in
    mids = {}
    state, act = None, np.zeros(0, int)
    order = np.arange(len(w))
    for j in range(n - 1, first - 1, -1):
        zb = edges[j + 1]
        new = order[(start <= zb) & ~np.isin(order, act)] if j < n - 1 else order[(start <= zb)]
        new = order[(start > edges[j]) & (start <= zb)] if j < n - 1 else order[start > edges[j]]
        if len(new):
            r = 1 + zb
            top = 4 / 27 * (L[new] + 1) if zb < 0.6 else (1 - 1 / r) * (L[new] / r**2 + 1 / r**3) * (1 + 1e-12)
            lo, hi = W[new].lo(), np.sqrt(W[new].hi() ** 2 + top) * (1 + 1e-12)
            wt = weight(zb, kap[new], L[new])
            # psi = 1, psi_x = -y: chi = psi_x - F phi, phi = 1/r. All directions (1, chi/wt) lie within the angle b of the angle a
            F = zb / r
            t0, t1 = np.arctan((-hi - F / r) / wt), np.arctan((-lo - F / r) / wt)
            a, b = 0.5 * (t0 + t1), 0.5 * (t1 - t0) + 1e-13
            s = State(np.stack([np.cos(a), np.sin(a)]), [0 * a, 0 * a])
            s.rho = np.stack([0 * a, np.tan(b)])
            if state is None or not len(act):
                state, act = s, new
            else:
                state.y, state.rho = np.concatenate([state.y, s.y], 1), np.concatenate([state.rho, s.rho], 1)
                state.lo = state.hi = state.ph = np.zeros(state.y.shape[1])
                act = np.concatenate([act, new])
        if not len(act):
            continue
        P = Panel(edges[j], zb, kap[act], L[act])
        mid, state = P.leftward(state)
        mid, state = mid.free(), state.scale().free()
        use = stop[act] > edges[j]
        if use.any():
            mids[j] = (act[use], mid.pick(use))
    # growing solution
    state, act = None, np.zeros(0, int)
    for j in range(first, n):
        if j not in mids:
            continue
        want, down = mids.pop(j)
        za, zb = edges[j], edges[j + 1]
        c = 0.5 * (za + zb)
        keep = np.argsort(want)
        want, down = want[keep], down.pick(keep)
        P = Panel(za, zb, kap[want], L[want])
        if c < 0.3:
            a, b = horizon(c, W[want], kap[want], L[want])
            wc = P.wc
            y0 = a * (1 + ball(c))
            y1 = b / Ball(wc)
            up = State(np.stack([y0.c, y1.c]), [y0.r, y1.r]).free()
            if zb >= 0.3 or j == n - 1 or 0.5 * (edges[j + 1] + edges[min(j + 2, n)]) >= 0.3:
                state, act = up.step(P.c2b()).scale().free(), want
        else:
            if state is None:  # from the series at z = 1/4 to the first panel
                a, b = horizon(0.25, W[want], kap[want], L[want])
                wt = weight(0.25, kap[want], L[want])
                y0, y1 = a * 1.25, b / Ball(wt)
                state, act = State(np.stack([y0.c, y1.c]), [y0.r, y1.r]).free(), want
                ex = ratio_edges(0.25, za)
                ex[-1] = za
                for xa, xb in zip(ex, ex[1:]):
                    _, state = Panel(xa, xb, kap[want], L[want]).rightward(state)
                    state.scale().free()
            pos = np.searchsorted(act, want)
            assert np.all(act[pos] == want)
            up, state = P.rightward(state.pick(pos))
            up, state = up.free(), state.scale().free()
            act = want
        p1, q1 = P.center(up)
        p2, q2 = P.center(down)
        wron = (q1 * p2 - p1 * q2) * (1 + ball(c))
        inv = Ball(2.0 * l[want] + 1) / wron
        V = np.asarray(tau)[:, None] ** np.arange(P.phi.shape[0])
        from balls import dot

        b = dot(V, P.phi, P.tp)
        f0, f1 = Ball(b.c[:, 0], b.r[:, 0]), Ball(b.c[:, 1], b.r[:, 1])
        G = (f0 * p1 + f1 * q1) * (f0 * p2 + f1 * q2) * inv
        sup = P.sup(up, THETA) * P.sup(down, THETA) * inv.up() / (1 + c - THETA * P.h) ** 2
        yield j, want, G, sup
