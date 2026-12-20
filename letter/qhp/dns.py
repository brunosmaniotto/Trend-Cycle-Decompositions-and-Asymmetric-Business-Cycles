"""The plucking model of Dupraz, Nakamura and Steinsson (2025, Journal of Monetary Economics
152, 103766) as published: the search and matching model of Fujita and Ramey (2012) with
match-specific productivity, endogenous separations and downward nominal wage rigidity.
Equation numbers refer to the paper and its online appendix B. Monthly frequency.

    log A' = rho_a log A + e_a,   log x' = rho_x log x + e_x          (1), (2)
    J(x)   = max(J^c(x), 0)                                             (3)
    J^c(x) = x A - w(x) + beta (1 - delta) E J'(x')                     (4)
    J(x_hire) = c / q,   q = theta^(-eta),   f = theta^(1 - eta)        (10)
  Nash bargaining
    J^c,N(x) = (1 - gamma)(A x - z) + beta (1 - delta) E[J^N'(x') - f' gamma J^N'(x_hire)]   (11)
    w^N(x)   = gamma A x + (1 - gamma) z + beta (1 - delta) E[gamma f' J^N'(x_hire)]         (12)
  Downward nominal wage rigidity, for ongoing matches and for the hiring wage
    w(x, w_-1) = max(w^N(x), w_-1 / Pi)                                 (13), (14)

Solution (appendix B.2): A on an 11-point Rouwenhorst grid, x on a 201-point Tauchen grid,
the inherited real wage on 401 points; iteration on (11) and (10), then on (B.3)-(B.4) with
linear interpolation in the wage. The third argument of J here is the inherited real wage,
last month's wage divided by inflation.

Simulation (appendix B.3): productivity A moves on its grid. Under Nash bargaining the
distribution of employment over x is tracked, (B.7)-(B.10). Under the wage floor the joint
distribution over x and the wage is tracked as the number of matches with wage at or below
each grid point, (B.11)-(B.16).

Output is the sum of A x over matches. In 100 x log:
    natural   output under Nash bargaining with the same shocks, relative to its level
              without aggregate shocks
    gap       output under the wage floor minus output under Nash bargaining

The paper does not state the width of the grid for x; three unconditional standard
deviations are used here (Tauchen's default).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import norm

from .dgp import Calibration
from .nk import rouwenhorst


@dataclass(frozen=True)
class DNSParams:
    beta: float = 0.96 ** (1.0 / 12.0)
    eta: float = 0.5
    c: float = 0.30
    z: float = 0.95
    delta: float = 0.019
    rho_a: float = 0.98
    rho_x: float = 0.98
    infl: float = 1.02 ** (1.0 / 12.0)
    gamma: float = 0.43          # 0.57 in their calibration under Nash bargaining
    sd_a: float = 0.015          # unconditional sd of log A (0.016 under Nash)
    sd_x: float = 0.015          # unconditional sd of log x (0.021 under Nash)
    n_a: int = 11
    n_x: int = 201
    n_w: int = 401
    width_x: float = 3.0


def tauchen(n: int, rho: float, sd: float, width: float):
    """Grid and transition matrix for an AR(1) with unconditional sd `sd` (Tauchen 1986)."""
    g = np.linspace(-width * sd, width * sd, n)
    step = g[1] - g[0]
    s = sd * np.sqrt(1.0 - rho ** 2)
    mu = rho * g[:, None]
    P = norm.cdf((g[None, :] + step / 2 - mu) / s) - norm.cdf((g[None, :] - step / 2 - mu) / s)
    P[:, 0] = norm.cdf((g[0] + step / 2 - mu[:, 0]) / s)
    P[:, -1] = 1.0 - norm.cdf((g[-1] - step / 2 - mu[:, 0]) / s)
    return g, P


def finding_rate(J_hire, p: DNSParams):
    return np.minimum(1.0, (np.maximum(J_hire, 0.0) / p.c) ** ((1.0 - p.eta) / p.eta))


def solve(p: DNSParams = DNSParams(), tol: float = 1e-9, max_iter: int = 20000, wage_floor: bool = True):
    """Returns the grids, the Nash solution (JN, wN, fN) and, with wage_floor, J on
    (A, x, inherited wage) and the finding rate f on (A, inherited hiring wage)."""
    la, PA = rouwenhorst(p.n_a, p.rho_a, p.sd_a * np.sqrt(1.0 - p.rho_a ** 2))
    lx, PX = tauchen(p.n_x, p.rho_x, p.sd_x, p.width_x)
    A, x = np.exp(la), np.exp(lx)
    ih = p.n_x // 2                                   # x_hire = 1
    bd = p.beta * (1.0 - p.delta)
    Ax = A[:, None] * x[None, :]
    JN = np.maximum((1.0 - p.gamma) * (Ax - p.z) / (1.0 - bd), 0.0)
    for it in range(max_iter):
        f = finding_rate(JN[:, ih], p)
        cont = PA @ (JN @ PX.T - (p.gamma * f * JN[:, ih])[:, None])
        new = np.maximum((1.0 - p.gamma) * (Ax - p.z) + bd * cont, 0.0)
        step = np.abs(new - JN).max()
        JN = new
        if step < tol:
            break
    else:
        raise RuntimeError("Nash value did not converge")
    fN = finding_rate(JN[:, ih], p)
    wN = p.gamma * Ax + (1.0 - p.gamma) * p.z + bd * p.gamma * (PA @ (fN * JN[:, ih]))[:, None]
    out = dict(la=la, PA=PA, lx=lx, PX=PX, A=A, x=x, ih=ih, JN=JN, wN=wN, fN=fN, nash_iterations=it + 1)
    if not wage_floor:
        return out
    wg = np.linspace(wN.min(), wN.max(), p.n_w)
    W = np.maximum(wN[:, :, None], wg[None, None, :])            # wage paid
    nxt = W / p.infl                                             # wage inherited next month
    flow = Ax[:, :, None] - W
    pos = np.clip((nxt - wg[0]) / (wg[1] - wg[0]), 0.0, p.n_w - 1.0)   # linear interpolation in the wage, fixed weights
    k = np.minimum(pos.astype(int), p.n_w - 2)
    fr = pos - k
    J = np.repeat(JN[:, :, None], p.n_w, axis=2)
    for it in range(1, max_iter + 1):
        G = np.tensordot(PA, np.matmul(PX, J), axes=(1, 0))      # E J' by today's (A, x) and next inherited wage
        EJ = (1.0 - fr) * np.take_along_axis(G, k, axis=2) + fr * np.take_along_axis(G, k + 1, axis=2)
        new = np.maximum(flow + bd * EJ, 0.0)
        step = np.abs(new - J).max()
        J = new
        if step < tol:
            out.update(wg=wg, J=J, f=finding_rate(J[:, ih, :], p), iterations=it)
            return out
    raise RuntimeError("value iteration did not converge")


def productivity_path(n: int, rng: np.random.Generator, sol: dict, p: DNSParams = DNSParams(), burn: int = 600,
                      on_grid: bool = False):
    """Path of log A of length n + burn. By default the Gaussian AR(1) of equation (1), with the
    solution interpolated between grid points in the simulation; with on_grid the Markov chain
    on the solution grid, started from its stationary distribution."""
    if not on_grid:
        e = rng.normal(0.0, p.sd_a * np.sqrt(1.0 - p.rho_a ** 2), n + burn)
        la = np.empty(n + burn)
        prev = rng.normal(0.0, p.sd_a)
        for t in range(n + burn):
            prev = p.rho_a * prev + e[t]
            la[t] = prev
        return la
    PA = sol["PA"]
    w = np.full(PA.shape[0], 1.0 / PA.shape[0])
    for _ in range(2000):
        w = w @ PA
    cum = np.cumsum(PA, axis=1)
    u = rng.random(n + burn + 1)
    idx = np.empty(n + burn, dtype=int)
    prev = min(int(np.searchsorted(np.cumsum(w), u[0])), PA.shape[0] - 1)
    for t in range(n + burn):
        prev = min(int(np.searchsorted(cum[prev], u[t + 1])), PA.shape[0] - 1)
        idx[t] = prev
    return sol["la"][idx]


def _bracket(la_path: np.ndarray, grid: np.ndarray):
    """Lower grid index and weight on the upper point for linear interpolation in log A
    (values outside the grid are held at its ends)."""
    v = np.clip(la_path, grid[0], grid[-1])
    k = np.clip(np.searchsorted(grid, v, side="right") - 1, 0, grid.size - 2)
    return k, (v - grid[k]) / (grid[k + 1] - grid[k])


def nash_path(la_path: np.ndarray, sol: dict, p: DNSParams = DNSParams()):
    """Unemployment, output, finding rate and destruction rate under Nash bargaining along a
    path of log A, (B.7)-(B.10). Starts from all matches at x_hire."""
    x, PX, ih, JN = sol["x"], sol["PX"], sol["ih"], sol["JN"]
    k, om = _bracket(la_path, sol["la"])
    n = np.zeros(p.n_x)
    n[ih] = 0.95
    T = la_path.size
    u, y, f, s = (np.empty(T) for _ in range(4))
    for t in range(T):
        Jt = (1.0 - om[t]) * JN[k[t]] + om[t] * JN[k[t] + 1]
        N_prev = n.sum()
        n_beg = (1.0 - p.delta) * (n @ PX)
        keep = n_beg * (Jt > 0.0)
        s[t] = p.delta + (n_beg.sum() - keep.sum()) / N_prev
        f[t] = finding_rate(Jt[ih], p)
        n = keep
        n[ih] += f[t] * (1.0 - (1.0 - s[t]) * N_prev)
        u[t] = 1.0 - n.sum()
        y[t] = np.exp(la_path[t]) * (n @ x)
    return dict(u=u, y=y, f=f, s=s)


def floor_path(la_path: np.ndarray, sol: dict, p: DNSParams = DNSParams(), as_coded: bool = False):
    """The same under the wage floor, (B.11)-(B.16). m[i, j] is the number of matches with
    productivity x_i and wage at or below the j-th grid point.

    as_coded reproduces one feature of the authors' replication code (simulate.m, read on
    2026-12-12) that differs from the equations of the paper: when the firm decides whether
    to continue a match and how many vacancies to post, a wage held up by the floor is
    valued as if it had been eroded by one more month of inflation."""
    x, PX, ih, wg, J, wN = sol["x"], sol["PX"], sol["ih"], sol["wg"], sol["J"], sol["wN"]
    n_w = wg.size
    k, om = _bracket(la_path, sol["la"])
    # erosion by inflation: the distribution of w / Pi, by linear interpolation of the count
    pos = np.minimum(p.infl * wg, wg[-1])
    ke = np.clip(np.searchsorted(wg, pos, side="right") - 1, 0, n_w - 2)
    frac = (pos - wg[ke]) / (wg[ke + 1] - wg[ke])
    cols, rows = np.arange(n_w), np.arange(p.n_x)
    PXt = np.ascontiguousarray(PX.T)
    if as_coded:
        pos_c = np.clip((wg / p.infl - wg[0]) / (wg[1] - wg[0]), 0.0, n_w - 1.0)
        kc = np.minimum(pos_c.astype(int), n_w - 2)
        fc = pos_c - kc
    wN0 = (1.0 - om[0]) * wN[k[0]] + om[0] * wN[k[0] + 1]
    m = np.zeros((p.n_x, n_w))
    m[ih, min(np.searchsorted(wg, wN0[ih] - 1e-12), n_w - 1):] = 0.95
    w_new = wN0[ih]
    T = la_path.size
    u, y, f, s, binds = (np.empty(T) for _ in range(5))
    for t in range(T):
        Jt = (1.0 - om[t]) * J[k[t]] + om[t] * J[k[t] + 1]                        # (n_x, n_w)
        if as_coded:
            Jt = (1.0 - fc) * Jt[:, kc] + fc * Jt[:, kc + 1]
        wNt = (1.0 - om[t]) * wN[k[t]] + om[t] * wN[k[t] + 1]
        jN = np.minimum(np.searchsorted(wg, wNt - 1e-12), n_w - 1)                # first grid point at or above the Nash wage
        N_prev = m[:, -1].sum()
        m = (1.0 - p.delta) * (PXt @ m)                                           # (B.11)
        total = m[:, -1].sum()
        m = np.where(cols[None, :] < jN[:, None], 0.0, m)                         # (B.12): wages below Nash are raised to it
        last = (Jt > 0.0).sum(axis=1) - 1                                         # last wage at which the match continues
        cap = np.where(last >= jN, m[rows, np.maximum(last, 0)], 0.0)
        m = np.minimum(m, cap[:, None])                                           # (B.14)
        left = m[:, -1].sum()
        s[t] = p.delta + (total - left) / N_prev                                  # (B.13)
        binds[t] = (left - m[rows, jN].sum()) / max(left, 1e-300)                 # share of continuing matches paid above Nash
        w_in = w_new / p.infl
        w_new = max(wNt[ih], w_in)                                                # (14)
        f[t] = finding_rate(np.interp(w_in, wg, Jt[ih]), p)
        m[ih, min(np.searchsorted(wg, w_new - 1e-12), n_w - 1):] += f[t] * (1.0 - (1.0 - s[t]) * N_prev)   # (B.15)
        n = m[:, -1]
        u[t] = 1.0 - n.sum()
        y[t] = np.exp(la_path[t]) * (n @ x)
        m = (1.0 - frac) * m[:, ke] + frac * m[:, ke + 1]                         # (B.16)
    return dict(u=u, y=y, f=f, s=s, binds=binds)


def simulate_months(n: int, rng: np.random.Generator, sol: dict, p: DNSParams = DNSParams(), burn: int = 300,
                    wage_floor: bool = True, on_grid: bool = False, as_coded: bool = True):
    la = productivity_path(n, rng, sol, p, burn, on_grid)
    out = dict(a=la[burn:])
    out.update({k + "N": v[burn:] for k, v in nash_path(la, sol, p).items()})
    if wage_floor:
        out.update({k: v[burn:] for k, v in floor_path(la, sol, p, as_coded).items()})
    return out


def nash_steady_output(sol: dict, p: DNSParams = DNSParams()):
    """Output and unemployment under Nash bargaining with A fixed at one."""
    path = nash_path(np.zeros(6000), sol, p)
    return float(path["y"][-1]), float(path["u"][-1])


def simulate_dns(T: int, rng: np.random.Generator, sol: dict, p: DNSParams = DNSParams(),
                 cal: Calibration = Calibration(), as_coded: bool = True):
    """T quarters. Returns dict(y, trend, natural, gap, at_bound, u), as plucking.simulate_pluck.
    as_coded = True gives the model that reproduces the published numbers (see floor_path)."""
    shocks = rng.normal(0.0, 1.0, T)
    m = simulate_months(3 * T, rng, sol, p, as_coded=as_coded)
    q = lambda v: np.asarray(v, dtype=float).reshape(T, 3).mean(axis=1)
    y_ss, _ = nash_steady_output(sol, p)
    natural = 100.0 * q(np.log(m["yN"]) - np.log(y_ss))
    gap = 100.0 * q(np.log(m["y"]) - np.log(m["yN"]))
    tr = np.cumsum(cal.g0 + np.cumsum(cal.sigma_zeta * shocks))
    return dict(y=tr + natural + gap, trend=tr, natural=natural, gap=gap, at_bound=q(m["binds"]) > 0.5,
                u=100.0 * q(m["u"]))


def turning_points(u: np.ndarray, X: float = 1.5):
    """Business cycle peaks (unemployment lows) and troughs (unemployment highs): a port of the
    authors' findpeaksandtroughs.m, the algorithm of appendix A.2 with two additions made in
    their code: the search starts with whichever of a peak or a trough is confirmed first,
    and the last candidate in the sample is kept. u in percent. Returns two index arrays."""
    T = u.size

    def first(sign):
        cand = 0
        for t in range(1, T):
            if sign * (u[t] - u[cand]) < 0:
                cand = t
            elif sign * (u[t] - u[cand]) >= X:
                return cand
        return T                                    # never confirmed

    looking = "peak" if first(1.0) <= first(-1.0) else "trough"
    peaks, troughs = [], []
    cand = 0
    for t in range(1, T):
        if looking == "peak":
            if u[t] < u[cand]:
                cand = t
            elif u[t] >= u[cand] + X:
                peaks.append(cand)
                looking, cand = "trough", t
        if looking == "trough":                     # not elif: as in the original, the month that confirms a peak is tested again
            if u[t] > u[cand]:
                cand = t
            elif u[t] <= u[cand] - X:
                troughs.append(cand)
                looking, cand = "peak", t
    (troughs if looking == "trough" else peaks).append(cand)
    return np.array(peaks, dtype=int), np.array(troughs, dtype=int)


def cycle_statistics(u: np.ndarray, X: float = 1.5, max_size: float = 6.5, extra: dict | None = None):
    """The statistics of the paper's Table 3 for one sample of the unemployment rate (percent):
    a port of the authors' contractionsexpansions.m, truncation.m and dopluckingregressions.m.
    The sample is cut to start and end with a peak. Expansions and contractions of max_size
    or more are left out, and so are their months when the mean and standard deviation of
    unemployment are taken (this is how the calibration targets are computed). Regressions
    need five pairs. `extra` holds other monthly series to average over the same months."""
    nan = dict(mean=np.nan, sd=np.nan, b_exp_on_con=np.nan, r2_exp_on_con=np.nan, b_con_on_exp=np.nan,
               r2_con_on_exp=np.nan, speed_exp=np.nan, speed_con=np.nan, dur_exp=np.nan, dur_con=np.nan)
    pk, tr = turning_points(u, X)
    if pk.size == 0 or tr.size == 0:
        return nan
    if tr[0] < pk[0]:
        tr = tr[1:]
    if tr.size and tr[-1] > pk[-1]:
        tr = tr[:-1]
    if tr.size == 0 or pk.size != tr.size + 1:
        return nan
    con = u[tr] - u[pk[:-1]]
    exp = u[tr] - u[pk[1:]]
    dcon = (tr - pk[:-1]).astype(float)
    dexp = (pk[1:] - tr).astype(float)
    which = np.zeros(u.size)
    for n in range(con.size):
        which[pk[n]:tr[n] + 1] = con[n]
    for n in range(exp.size):                       # written second, so a trough month belongs to the expansion
        which[tr[n]:pk[n + 1] + 1] = exp[n]
    keep = np.abs(which) < max_size                 # months outside the first and last peak have size zero and are kept
    out = dict(mean=u[keep].mean(), sd=u[keep].std(ddof=1))
    if extra:
        out.update({k: v[keep].mean() for k, v in extra.items()})

    def reg(xs, ys):
        ok = (xs < max_size) & (ys < max_size)
        xs, ys = xs[ok], ys[ok]
        if xs.size < 5:
            return np.nan, np.nan
        return np.polyfit(xs, ys, 1)[0], np.corrcoef(xs, ys)[0, 1] ** 2

    out["b_exp_on_con"], out["r2_exp_on_con"] = reg(con, exp)
    out["b_con_on_exp"], out["r2_con_on_exp"] = reg(exp[:-1], con[1:])
    ce, cc = exp < max_size, con < max_size
    out.update(speed_exp=(exp[ce] / (dexp[ce] / 12.0)).mean() if ce.any() else np.nan,
               speed_con=(con[cc] / (dcon[cc] / 12.0)).mean() if cc.any() else np.nan,
               dur_exp=dexp[ce].mean() if ce.any() else np.nan, dur_con=dcon[cc].mean() if cc.any() else np.nan)
    return out
