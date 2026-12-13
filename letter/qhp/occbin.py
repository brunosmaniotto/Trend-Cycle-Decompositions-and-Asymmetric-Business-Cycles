"""Piecewise-linear solution of models with occasionally binding constraints, after Guerrieri and
Iacoviello (2015, JME): the OccBin method, written from the paper's description.

A model is a function f(y_next, y, y_last, e, regime) that returns one residual per variable; `regime` is a
tuple of booleans, one per constraint, True where that constraint is in its alternative state (for example
the interest rate at its bound) and False where it is in the reference state. Every regime is linearised
around the steady state of the reference regime:

    A E y' + B y + C y_last + D e + k = 0        (deviations from the steady state; k = 0 in the reference regime)

In the reference regime the solution is y = P y_last + Q e. Given a state and a shock, agents expect no
further shocks; for a guessed sequence of regimes over the next periods the linear systems are solved
backwards from the date after which the reference regime holds for ever, the path is computed forwards,
and the guess is updated where the path violates a constraint, until the guess is confirmed.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.linalg import ordqz

from .perturb import derivatives


@dataclass
class Constraint:
    """relax(Y, Y_last): in the reference state, True in the periods where the alternative state must take over.
    rebind(Y, Y_last): in the alternative state, True in the periods where the reference state must return.
    Y is the path of the variables in levels, one row per period; Y_last is the same path one period earlier."""
    relax: callable
    rebind: callable


@dataclass
class Linear:
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray
    k: np.ndarray


def linearise(f, ybar, n_e, regime) -> Linear:
    n = len(ybar)
    ybar = np.asarray(ybar, float)

    def stacked(v):
        return f(v[:n], v[n:2 * n], v[2 * n:3 * n], v[3 * n:], regime)

    val, jac, _ = derivatives(stacked, np.concatenate([ybar, ybar, ybar, np.zeros(n_e)]))
    return Linear(jac[:, :n], jac[:, n:2 * n], jac[:, 2 * n:3 * n], jac[:, 3 * n:], val)


def solve_reference(lin: Linear):
    """P and Q of y = P y_last + Q e for A E y' + B y + C y_last + D e = 0, by generalised Schur decomposition.
    Roots on the unit circle count as stable, so a model may carry a level that shocks move for good."""
    n = lin.B.shape[0]
    I, Z0 = np.eye(n), np.zeros((n, n))
    lhs = np.block([[I, Z0], [Z0, lin.A]])                 # times [y; y']
    rhs = np.block([[Z0, I], [-lin.C, -lin.B]])            # times [y_last; y]
    inside = lambda alpha, beta: np.abs(alpha) <= (1.0 + 1e-8) * np.abs(beta)
    S, T, alpha, beta, Q, Z = ordqz(rhs, lhs, sort=inside, output="real")
    stable = int(inside(alpha, beta).sum())
    if stable != n:
        raise ValueError(f"{stable} stable roots for {n} variables: " + ("no stable solution" if stable < n else "indeterminate"))
    P = np.linalg.solve(Z[:n, :n].T, Z[n:, :n].T).T
    Qm = -np.linalg.solve(lin.A @ P + lin.B, lin.D)
    return P, Qm


class PiecewiseLinear:
    def __init__(self, f, ybar, n_e, constraints, horizon=60, max_iter=50):
        self.ybar = np.asarray(ybar, float)
        self.n, self.n_e = self.ybar.size, n_e
        self.constraints = list(constraints)
        self.nc = len(self.constraints)
        self.horizon, self.max_iter = horizon, max_iter
        self.lin = {r: linearise(f, self.ybar, n_e, r) for r in product((False, True), repeat=self.nc)}
        self.ref = (False,) * self.nc
        if np.abs(self.lin[self.ref].k).max() > 1e-8:
            raise ValueError(f"not a steady state of the reference regime: largest residual {np.abs(self.lin[self.ref].k).max():.2e} "
                             f"in equation {np.abs(self.lin[self.ref].k).argmax()}")
        self.P, self.Q = solve_reference(self.lin[self.ref])
        self.unconfirmed = 0
        self.unconfirmed_gap = np.zeros(self.n)

    def _path(self, y_last, e, guess):
        """Path of deviations over the horizon for a regime guess (horizon by nc booleans)."""
        H = self.horizon
        last = int(np.flatnonzero(guess.any(axis=1)).max()) + 1 if guess.any() else 0
        Ps, ds, Q0 = [None] * last, [None] * last, None
        P_next, d_next = self.P, np.zeros(self.n)
        for t in range(last - 1, -1, -1):
            L = self.lin[tuple(bool(v) for v in guess[t])]
            M = L.A @ P_next + L.B
            sol = np.linalg.solve(M, np.column_stack([-L.C, -(L.A @ d_next + L.k), -L.D]))
            Ps[t], ds[t] = sol[:, :self.n], sol[:, self.n]
            if t == 0:
                Q0 = sol[:, self.n + 1:]
            P_next, d_next = Ps[t], ds[t]
        path = np.empty((H, self.n))
        y = y_last
        for t in range(H):
            if t < last:
                y = Ps[t] @ y + ds[t] + (Q0 @ e if t == 0 else 0.0)
            else:
                y = self.P @ y + (self.Q @ e if t == 0 else 0.0)
            path[t] = y
        return path

    def _update(self, y_last, path, guess):
        levels = path + self.ybar
        lagged = np.vstack([y_last + self.ybar, levels[:-1]])
        new = np.empty_like(guess)
        for j, c in enumerate(self.constraints):
            new[:, j] = np.where(guess[:, j], ~c.rebind(levels, lagged), c.relax(levels, lagged))
        new[self.horizon - 1] = False
        return new

    def step(self, y_last, e, guess=None):
        """One period: deviation of this period's variables, the regime in force, and the guess used.

        The guess is updated as in the authors' toolkit until it is confirmed. It can instead come to
        alternate between two sequences, typically two neighbouring dates for the return of the reference
        regime, neither of which meets both conditions (in discrete time such a date need not exist). The
        sequence with fewer periods in the alternative regime is then kept, the period is counted in
        `unconfirmed`, and `unconfirmed_gap` records, variable by variable, the largest difference between the
        two candidates in the current period."""
        H = self.horizon
        guess = np.zeros((H, self.nc), dtype=bool) if guess is None else guess.copy()
        guess[H - 1] = False
        trail = []
        for _ in range(self.max_iter):
            path = self._path(y_last, e, guess)
            new = self._update(y_last, path, guess)
            if np.array_equal(new, guess):
                return path[0], tuple(bool(v) for v in guess[0]), guess
            if len(trail) >= 1 and np.array_equal(new, trail[-1][0]):       # alternating between two guesses
                other_guess, other_path = trail[-1]
                if other_guess.sum() < guess.sum():
                    guess, path, other_path = other_guess, other_path, path
                self._record(path, other_path)
                return path[0], tuple(bool(v) for v in guess[0]), guess
            trail.append((guess, path))
            guess = new
        path = self._path(y_last, e, guess)
        self._record(path, trail[-1][1])
        return path[0], tuple(bool(v) for v in guess[0]), guess

    def _record(self, path, other):
        self.unconfirmed += 1
        self.unconfirmed_gap = np.maximum(self.unconfirmed_gap, np.abs(path[0] - other[0]))

    def simulate(self, shocks, y0=None):
        """Levels of the variables and the regimes for a T by n_e array of shocks (each period agents expect
        no further shocks). y0 is the deviation of the state before the first period (default zero)."""
        shocks = np.atleast_2d(np.asarray(shocks, float))
        T = shocks.shape[0]
        out = np.empty((T, self.n))
        regimes = np.zeros((T, self.nc), dtype=bool)
        y = np.zeros(self.n) if y0 is None else np.asarray(y0, float)
        guess = None
        for t in range(T):
            start = None
            if guess is not None:                            # last period's confirmed plan, moved one period on
                start = np.vstack([guess[1:], np.zeros((1, self.nc), dtype=bool)])
            y, regime, guess = self.step(y, shocks[t], start)
            out[t] = y
            regimes[t] = regime
        return out + self.ybar, regimes

    def simulate_linear(self, shocks, y0=None):
        """The reference regime only (constraints ignored)."""
        shocks = np.atleast_2d(np.asarray(shocks, float))
        out = np.empty((shocks.shape[0], self.n))
        y = np.zeros(self.n) if y0 is None else np.asarray(y0, float)
        for t in range(shocks.shape[0]):
            y = self.P @ y + self.Q @ shocks[t]
            out[t] = y
        return out + self.ybar
