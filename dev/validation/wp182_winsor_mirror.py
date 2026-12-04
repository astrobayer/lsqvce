#!/usr/bin/env python3
"""WP-182 mirror: lsqvce.kernel.winsorDeficit (Huber's winsorisation of an arc).

A line-for-line port of the MATLAB kernel, checked by Monte Carlo.

The robust noise estimator under Huber's influence whitens the arc's residual,
z = C e with P = C'C, and winsorises every innovation whose standardised value
u_i = z_i / sqrt(W_ii) (W = C^-T R C^-1, the projector of the whitened residual)
lies beyond c in units of the scale: delta_i = (psi(u_i) - u_i) / sqrt(W_ii),
D = C^-1 delta. For Gaussian data
    E[etilde etilde'] = R + Z (2 (k1 - 1) I + H) Z',   Z = R C^-1 D_W^-1/2,
k1 = E[psi'], H_ij = E[g(u_i) g(u_j)], g = psi - id (Stein's lemma for the
cross term). du / dt are minus the lag sums / the law trace of the second term.
Under a white law C = I and u is Baarda's w.

Printed per law (white, AR(1) phi 0.5 / 0.9 / 0.98, AR(2), and AR(1) 0.9 with
two axes and excluded rows): (mean Omega - (s - du)) / s_0 at lags 0..2 and the
Monte Carlo standard error, for the exact form and the first-order form
(H diagonal). The exact form must sit within ~2 se everywhere.

Then the WP-182 review round's comparison on a red arc (AR(1) phi 0.9, 256
epochs): the first form shifted each epoch on its own Baarda w, whose
neighbours correlate -0.5 -- after six blunders of 10 sigma it left max |w| at
10 .. 22 c, the whitened form within 1.42 c (|u| within 1.38 c); and the level
under 2 % such blunders (the scale's fixed point, the law known): x 7.5 the
clean pair for the first form, +9 % for the whitened one (Huber's own bias:
each blunder is two clipped innovations, b and -phi b).

Run:  python3 dev/validation/wp182_winsor_mirror.py
Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic),
model Claude Opus 5.5 -- WP-182 (numerics review of 7.5.0, N-001); the
whitened kernel and the red-arc comparison the same day (WP-182 review round).
"""
import numpy as np
from scipy import integrate
from scipy.interpolate import PchipInterpolator
from scipy.linalg import qr, solve_triangular, toeplitz
from scipy.special import erf, erfc


def npdf(x):
    return np.exp(-np.asarray(x) ** 2 / 2) / np.sqrt(2 * np.pi)


def clip_mean(mu, sd, c):
    a = (-c - mu) / sd
    b = (c - mu) / sd
    pa = erfc(-a / np.sqrt(2)) / 2
    qb = erfc(b / np.sqrt(2)) / 2
    return c * qb - c * pa + mu * (1 - qb - pa) + sd * (npdf(a) - npdf(b))


def h_table(c, k1, k2):
    rho = np.cos(np.linspace(np.pi, 0, 801))
    h = np.zeros_like(rho)
    for i in range(1, len(rho) - 1):
        r = rho[i]
        sd = np.sqrt(1 - r * r)
        f = lambda x: (c - x) * (clip_mean(r * x, sd, c) - r * x) * npdf(x)
        h[i] = 2 * integrate.quad(f, c, c + 40, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    h[0] = -(1 - 2 * k1 + k2)
    h[-1] = 1 - 2 * k1 + k2
    return rho, h


C = 1.345
K1 = erf(C / np.sqrt(2))
K2 = K1 - 2 * C * npdf(C) + C**2 * erfc(C / np.sqrt(2))
RHO, HG = h_table(C, K1, K2)
HI = PchipInterpolator(RHO, HG)


def winsor_pointwise(P, E, X, excl, c, scale, nL, first_order=False):
    """The first form: each epoch shifted on its own Baarda w (kept for the comparison)."""
    m, d = E.shape
    D = np.zeros((m, d))
    du = np.zeros(nL)
    dt = 0.0
    gone = excl.all(axis=1)
    PD = P.copy()
    g = np.flatnonzero(gone)
    if g.size:
        Pg = P[:, g]
        PD = P - Pg @ np.linalg.solve(P[np.ix_(g, g)], Pg.T)
        PD[:, g] = 0
        PD[g, :] = 0
    for k in range(d):
        part = np.flatnonzero(excl[:, k] & ~gone)
        I = np.zeros((m, part.size))
        I[part, np.arange(part.size)] = 1
        Xk = np.hstack([I, X[k]])
        Xk[gone, :] = 0
        Xk = Xk[:, np.any(Xk != 0, axis=0)]
        R = PD.copy()
        if Xk.size:
            G = PD @ Xk
            s, U = np.linalg.eigh((Xk.T @ G + G.T @ Xk) / 2)
            keep = s > 1e3 * np.finfo(float).eps * max(s.max(), 0)
            T = G @ (U[:, keep] / np.sqrt(s[keep]))
            R = R - T @ T.T
        R = (R + R.T) / 2
        live = np.flatnonzero(~gone & ~excl[:, k] & (np.diag(R) > 0))
        dR = np.sqrt(np.diag(R)[live])
        u = (R[live, :] @ E[:, k]) / dR / scale
        D[live, k] = (np.clip(u, -c, c) - u) * scale / dR
        Z = R[:, live] / dR
        rho = R[np.ix_(live, live)] / np.outer(dR, dR)
        H = HI(np.clip(rho, -1, 1))
        if first_order:
            H = np.zeros_like(H)
        np.fill_diagonal(H, 1 - 2 * K1 + K2)
        Kmat = H + 2 * (K1 - 1) * np.eye(live.size)
        M = Z @ Kmat @ Z.T
        lag = np.array([np.trace(M, offset=-n) for n in range(nL)])
        du -= np.concatenate([[lag[0]], 2 * lag[1:]])
        off = H * rho
        np.fill_diagonal(off, 0)
        dt += (1 - K2) * live.size - off.sum()
    return D, du, dt


def winsor_deficit(P, E, X, excl, c, scale, nL, first_order=False):
    """The kernel: the standardised innovations u of z = C e (P = C'C) winsorised.
    W = I - Q Q', Q an orthonormal basis of the whitened design C X (pivoted QR of
    its Jacobi-scaled columns): no R is formed, so nothing is amplified by C."""
    m, d = E.shape
    D = np.zeros((m, d))
    du = np.zeros(nL)
    dt = 0.0
    gone = excl.all(axis=1)
    PD = P.copy()
    g = np.flatnonzero(gone)
    if g.size:
        Pg = P[:, g]
        PD = P - Pg @ np.linalg.solve(P[np.ix_(g, g)], Pg.T)
        PD[:, g] = 0
        PD[g, :] = 0
    ng = np.flatnonzero(~gone)
    Cu = np.linalg.cholesky(PD[np.ix_(ng, ng)]).T
    for k in range(d):
        part = np.flatnonzero(excl[:, k] & ~gone)
        I = np.zeros((m, part.size))
        I[part, np.arange(part.size)] = 1
        Xk = np.hstack([I, X[k]])
        Xk[gone, :] = 0
        Xk = Xk[:, np.any(Xk != 0, axis=0)]
        W = np.eye(ng.size)
        if Xk.size:
            Cx = Cu @ Xk[ng, :]
            cs = np.linalg.norm(Cx, axis=0)
            cs[cs == 0] = 1
            Qf, Rq, _ = qr(Cx / cs, mode='economic', pivoting=True)
            rd = np.abs(np.diag(Rq))
            r = int(np.sum(rd > np.sqrt(1e3 * np.finfo(float).eps) * max(rd.max(), 0)))
            W = W - Qf[:, :r] @ Qf[:, :r].T
        live = np.flatnonzero(np.diag(W) > 1e3 * np.finfo(float).eps)
        dW = np.sqrt(np.diag(W)[live])
        z = W @ (Cu @ E[ng, k])
        u = z[live] / dW / scale
        delta = np.zeros(ng.size)
        delta[live] = (np.clip(u, -c, c) - u) * scale / dW
        D[ng, k] = solve_triangular(Cu, delta, lower=False)
        Z = np.zeros((m, live.size))
        Z[ng, :] = Cu.T @ (W[:, live] / dW)
        rho = W[np.ix_(live, live)] / np.outer(dW, dW)
        H = HI(np.clip(rho, -1, 1))
        if first_order:
            H = np.zeros_like(H)
        np.fill_diagonal(H, 1 - 2 * K1 + K2)
        Kmat = H + 2 * (K1 - 1) * np.eye(live.size)
        M = Z @ Kmat @ Z.T
        lag = np.array([np.trace(M, offset=-n) for n in range(nL)])
        du -= np.concatenate([[lag[0]], 2 * lag[1:]])
        off = H * rho
        np.fill_diagonal(off, 0)
        dt += (1 - K2) * live.size - off.sum()
    return D, du, dt

def lag_sums(v, nL):
    return np.array([v @ v] + [2 * v[n:] @ v[:-n] for n in range(1, nL)])


def check(name, T, d=1, excl=None, n_arc=3000, nL=3, seed=3):
    m = T.shape[0]
    rng = np.random.default_rng(seed)
    L = np.linalg.cholesky(T)
    P = np.linalg.inv(T)
    X = [np.column_stack([np.ones(m), np.linspace(-1, 1, m)])] * d
    if excl is None:
        excl = np.zeros((m, d), bool)
    E0 = np.zeros((m, d))
    _, du, dt = winsor_deficit(P, E0, X, excl, C, 1.0, nL)
    _, du1, _ = winsor_deficit(P, E0, X, excl, C, 1.0, nL, first_order=True)
    # s: the lag sums of R per live axis (E[etilde etilde'] = R)
    s = np.zeros(nL)
    Rs = []
    for k in range(d):
        Xk = X[k]
        live = ~excl[:, k]
        Pk = np.linalg.inv(T[np.ix_(live, live)])
        Rk = np.zeros((m, m))
        Gk = Pk @ Xk[live]
        Rk[np.ix_(live, live)] = Pk - Gk @ np.linalg.solve(Xk[live].T @ Gk, Gk.T)
        Rs.append(Rk)
        s += np.array([np.trace(Rk)] + [2 * np.trace(Rk, offset=-n) for n in range(1, nL)])
    om = []
    for _ in range(n_arc):
        E = L @ rng.standard_normal((m, d))
        D, _, _ = winsor_deficit(P, E, X, excl, C, 1.0, nL)
        o = np.zeros(nL)
        for k in range(d):
            o += lag_sums(Rs[k] @ (E[:, k] + D[:, k]), nL)
        om.append(o)
    om = np.array(om)
    mean = om.mean(axis=0)
    se = om.std(axis=0) / np.sqrt(n_arc)
    ex = (mean - (s - du)) / s[0]
    fo = (mean - (s - du1)) / s[0]
    print(f"{name:22s} exact {np.round(ex, 4)}  first-order {np.round(fo, 4)}  se {np.round(se / s[0], 4)}")


def main():
    m = 48
    ar = lambda phi: toeplitz(phi ** np.arange(m))
    r = np.zeros(m)
    r[0], r[1] = 1, 1.6 / 1.8
    for k in range(2, m):
        r[k] = 1.6 * r[k - 1] - 0.8 * r[k - 2]
    for name, T in [("white", np.eye(m)), ("AR(1) 0.5", ar(0.5)), ("AR(1) 0.9", ar(0.9)),
                    ("AR(1) 0.98", ar(0.98)), ("AR(2) 1.6, -0.8", toeplitz(r))]:
        check(name, T)
    ex = np.zeros((m, 2), bool)
    ex[[5, 6], 0] = True
    ex[20, :] = True
    check("AR(1) 0.9, 2 axes, excl", ar(0.9), d=2, excl=ex, n_arc=2000)
    # one winsorised epoch: w -> +-c and v'Pv by psi^2 - w^2 (white law, small
    # noise: the blunder's leakage R_ij * 30 = 30 / 48 keeps every other |w| < c)
    T = np.eye(m)
    P = np.linalg.inv(T)
    rng = np.random.default_rng(7)
    e = 0.2 * rng.standard_normal(m)
    e[17] += 30
    X = [np.ones((m, 1))]
    D, _, _ = winsor_deficit(P, e[:, None], X, np.zeros((m, 1), bool), C, 1.0, 3)
    G = P @ X[0]
    R = P - G @ np.linalg.solve(X[0].T @ G, G.T)
    w0 = (R @ e) / np.sqrt(np.diag(R))
    w1 = (R @ (e + D[:, 0])) / np.sqrt(np.diag(R))
    e1 = e + D[:, 0]
    dv = (e1 @ R @ e1 - e @ R @ e) - (C**2 - w0[17] ** 2)
    print("one blunder: clipped", np.flatnonzero(np.abs(w0) > C).tolist(),
          f" w(17) {w0[17]:.3f} -> {w1[17]:.15f}  v'Pv error (rel) {dv / (e @ R @ e):.1e}")
    red_arc()


def red_arc(n_arc=200, n_lvl=60, m=256, phi=0.9):
    """Six blunders of 10 sigma on AR(1) arcs: max |u| and |w| after the shift
    (whitened vs pointwise), and the level of 2 % such blunders under the
    scale's fixed point (the law known), relative to the plain clean pair."""
    T = toeplitz(phi ** np.arange(m))
    P = np.linalg.inv(T)
    L = np.linalg.cholesky(T)
    X = [np.column_stack([np.ones(m), (np.arange(m) - (m - 1) / 2) / m])]
    G = P @ X[0]
    R = P - G @ np.linalg.solve(X[0].T @ G, G.T)
    Cu = np.linalg.cholesky(P).T
    Ci = np.linalg.inv(Cu)
    W = Ci.T @ R @ Ci
    ex = np.zeros((m, 1), bool)
    rng = np.random.default_rng(11)
    mx = {"whitened": [], "pointwise": []}
    for _ in range(n_arc):
        e = L @ rng.standard_normal(m)
        idx = rng.choice(m, 6, replace=False)
        e[idx] += 10 * np.sign(rng.standard_normal(6))
        for name, f in [("whitened", winsor_deficit), ("pointwise", winsor_pointwise)]:
            en = e + f(P, e[:, None], X, ex, C, 1.0, 2)[0][:, 0]
            mx[name].append([np.abs(Ci.T @ (R @ en) / np.sqrt(np.diag(W))).max() / C,
                             np.abs(R @ en / np.sqrt(np.diag(R))).max() / C])
    for name, v in mx.items():
        v = np.array(v)
        print(f"red arc, {name:9s}: max |u| / c {v[:, 0].max():.3f} (median {np.median(v[:, 0]):.3f}), "
              f"max |w| / c {v[:, 1].min():.3f} .. {v[:, 1].max():.3f}")
    rng = np.random.default_rng(5)
    tr = np.trace(R @ T)
    for eps in [0.0, 0.02]:
        E = []
        Ec = []
        for _ in range(n_lvl):
            e = L @ rng.standard_normal(m)
            Ec.append(e.copy())
            k = rng.random(m) < eps
            e[k] += 10 * rng.choice([-1, 1], k.sum())
            E.append(e)
        plain = sum(e @ R @ e for e in Ec) / (n_lvl * tr)
        for name, f in [("whitened", winsor_deficit), ("pointwise", winsor_pointwise)]:
            s = 1.0
            for _ in range(40):
                q = t = 0.0
                for e in E:
                    D, du, dt = f(P, e[:, None], X, ex, C, s, 2)
                    en = e + D[:, 0]
                    q += en @ R @ en
                    t += tr - dt
                s_new = np.sqrt(q / t)
                if abs(s_new - s) < 1e-6:
                    break
                s = s_new
            print(f"level, {100 * eps:.0f} % blunders, {name:9s}: {100 * (q / t / plain - 1):+.2f} % of the clean pair")

if __name__ == "__main__":
    main()
