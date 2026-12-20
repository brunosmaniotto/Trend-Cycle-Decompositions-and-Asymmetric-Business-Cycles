"""Second-order perturbation of a rational-expectations model, with no dependency beyond numpy and scipy.

The model is written in the form of Schmitt-Grohe and Uribe (2004, JEDC):

    E_t f(y_{t+1}, y_t, x_{t+1}, x_t) = 0,      x_{t+1} = h(x_t, sigma) + sigma * eta * eps_{t+1},      y_t = g(x_t, sigma),

with x the states (predetermined and exogenous) and y the controls. The solution is the second-order
expansion of g and h around the steady state:

    g ~ ys + gx dx + 1/2 gxx[dx, dx] + 1/2 gss,        h ~ xs + hx dx + 1/2 hxx[dx, dx] + 1/2 hss.

Derivatives of f are exact (forward-mode automatic differentiation carried to second order, class `Jet`),
so a model is an ordinary Python function of four sequences that uses +, -, *, /, ** and the `exp` and `log`
of this module. The first-order part uses the generalised Schur decomposition (Klein 2000), the second-order
part solves the linear systems of Schmitt-Grohe and Uribe directly. `simulate` gives the pruned simulation
of Kim, Kim, Schaumburg and Sims (2008), which is also what Dynare does with its `pruning` option.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import ordqz, solve


class Jet:
    """A number with its gradient and Hessian with respect to m underlying variables."""
    __slots__ = ("v", "g", "H")
    __array_priority__ = 1000

    def __init__(self, v, g, H):
        self.v, self.g, self.H = v, g, H

    @staticmethod
    def _lift(o, like):
        if isinstance(o, Jet):
            return o
        return Jet(float(o), np.zeros_like(like.g), np.zeros_like(like.H))

    def _unary(self, f, d1, d2):
        return Jet(f, d1 * self.g, d1 * self.H + d2 * np.outer(self.g, self.g))

    def __add__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v + o, self.g, self.H)
        return Jet(self.v + o.v, self.g + o.g, self.H + o.H)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.g, -self.H)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v * o, self.g * o, self.H * o)
        c = np.outer(self.g, o.g)
        return Jet(self.v * o.v, self.v * o.g + o.v * self.g, self.v * o.H + o.v * self.H + c + c.T)

    __rmul__ = __mul__

    def reciprocal(self):
        return self._unary(1.0 / self.v, -1.0 / self.v ** 2, 2.0 / self.v ** 3)

    def __truediv__(self, o):
        if not isinstance(o, Jet):
            return self * (1.0 / o)
        return self * o.reciprocal()

    def __rtruediv__(self, o):
        return self.reciprocal() * o

    def __pow__(self, p):
        if isinstance(p, Jet):
            return exp(p * log(self))
        return self._unary(self.v ** p, p * self.v ** (p - 1), p * (p - 1) * self.v ** (p - 2))

    def __rpow__(self, base):
        return exp(self * np.log(base))


def exp(a):
    if isinstance(a, Jet):
        e = np.exp(a.v)
        return a._unary(e, e, e)
    return np.exp(a)


def log(a):
    if isinstance(a, Jet):
        return a._unary(np.log(a.v), 1.0 / a.v, -1.0 / a.v ** 2)
    return np.log(a)


def derivatives(fun, point):
    """Value, Jacobian and Hessian of fun (a function of one sequence that returns a sequence) at point."""
    point = np.asarray(point, float)
    m = point.size
    eye = np.eye(m)
    zero = np.zeros((m, m))
    out = fun([Jet(point[i], eye[i], zero) for i in range(m)])
    out = [Jet._lift(o, Jet(0.0, eye[0], zero)) for o in out]
    return (np.array([o.v for o in out]), np.array([o.g for o in out]), np.array([o.H for o in out]))


@dataclass
class Solution:
    ys: np.ndarray
    xs: np.ndarray
    eta: np.ndarray       # nx by ne, loading of the innovations on next period's states
    gx: np.ndarray        # ny by nx
    hx: np.ndarray        # nx by nx
    gxx: np.ndarray       # ny by nx by nx
    hxx: np.ndarray       # nx by nx by nx
    gss: np.ndarray       # ny
    hss: np.ndarray       # nx
    eigenvalues: np.ndarray


def solve_second_order(f, ys, xs, eta, tol=1e-8) -> Solution:
    """Second-order solution of E f(y', y, x', x) = 0 around the steady state (ys, xs).

    f takes four sequences (y', y, x', x) and returns ny + nx residuals. eta (nx by ne) loads innovations
    with unit variance on next period's states. Raises if (ys, xs) is not a steady state or if the number
    of stable roots differs from the number of states.
    """
    ys, xs, eta = np.asarray(ys, float), np.asarray(xs, float), np.atleast_2d(np.asarray(eta, float))
    ny, nx = ys.size, xs.size
    n = ny + nx

    def stacked(v):
        return f(v[:ny], v[ny:2 * ny], v[2 * ny:2 * ny + nx], v[2 * ny + nx:])

    val, jac, hes = derivatives(stacked, np.concatenate([ys, ys, xs, xs]))
    if val.size != n:
        raise ValueError(f"{val.size} equations for {n} variables")
    if np.abs(val).max() > tol:
        raise ValueError(f"not a steady state: largest residual {np.abs(val).max():.2e} in equation {np.abs(val).argmax()}")
    fyp, fy, fxp, fx = jac[:, :ny], jac[:, ny:2 * ny], jac[:, 2 * ny:2 * ny + nx], jac[:, 2 * ny + nx:]

    # First order: A [x'; y'] = B [x; y] with A = -[fx', fy'], B = [fx, fy]; stable roots first.
    A = -np.hstack([fxp, fyp])
    B = np.hstack([fx, fy])
    S, T, alpha, beta, Q, Z = ordqz(B, A, sort="iuc", output="real")
    with np.errstate(divide="ignore", invalid="ignore"):
        eig = np.abs(alpha) / np.abs(beta)
    n_stable = int((eig < 1.0).sum())
    if n_stable != nx:
        raise ValueError(f"{n_stable} stable roots for {nx} states: "
                         + ("no stable solution" if n_stable < nx else "indeterminate"))
    Z11, Z21 = Z[:nx, :nx], Z[nx:, :nx]
    gx = solve(Z11.T, Z21.T).T
    hx = Z11 @ solve(T[:nx, :nx], S[:nx, :nx]) @ np.linalg.inv(Z11)

    # Second order in the states: fy' G (hx kron hx) + fy G + (fy' gx + fx') H = -D2f[M, M].
    M = np.vstack([gx @ hx, gx, hx, np.eye(nx)])                       # d(y', y, x', x) / dx
    rhs = -np.einsum("iab,aj,bk->ijk", hes, M, M).reshape(n, nx * nx)
    C = np.kron(hx, hx)
    A1 = np.hstack([fy, fyp @ gx + fxp])                               # multiplies [G; H]
    A2 = np.hstack([fyp, np.zeros((n, nx))])                           # multiplies [G; H] (hx kron hx)
    big = np.kron(np.eye(nx * nx), A1) + np.kron(C.T, A2)
    sol = solve(big, rhs.reshape(-1, order="F")).reshape(n, nx * nx, order="F")
    gxx = sol[:ny].reshape(ny, nx, nx)
    hxx = sol[ny:].reshape(nx, nx, nx)

    # Second order in the scale of the shocks.
    N = np.vstack([gx @ eta, np.zeros((ny, eta.shape[1])), eta, np.zeros((nx, eta.shape[1]))])
    r = -(np.einsum("iab,ae,be->i", hes, N, N) + fyp @ np.einsum("ijk,je,ke->i", gxx, eta, eta))
    s = solve(np.hstack([fyp + fy, fyp @ gx + fxp]), r)
    return Solution(ys, xs, eta, gx, hx, gxx, hxx, s[:ny], s[ny:], np.sort(eig))


def simulate(sol: Solution, innovations, pruned=True, order=2, x0=None):
    """Paths of the states and the controls for a T by ne array of innovations with unit variance.

    Returns (x, y) with x[t] the state in period t and y[t] the controls in period t; innovations[t] arrives
    in period t (it moves x[t]). x0 is the state of the first period before its innovation (default: the
    steady state), which is how Dynare starts a simulation. The pruned simulation keeps a first-order state
    beside the full one and feeds only the first-order state into the quadratic terms.
    """
    e = np.atleast_2d(np.asarray(innovations, float))
    T = e.shape[0]
    nx, ny = sol.xs.size, sol.ys.size
    x = np.zeros((T, nx))
    y = np.zeros((T, ny))
    second = order >= 2
    full = np.zeros(nx) if x0 is None else np.asarray(x0, float) - sol.xs
    first = full.copy()
    shock = e @ sol.eta.T
    for t in range(T):
        if t > 0:
            q = first if pruned else full
            nxt = sol.hx @ full
            if second:
                nxt = nxt + 0.5 * (sol.hxx @ q) @ q + 0.5 * sol.hss
            first = sol.hx @ first
            full = nxt
        first = first + shock[t]
        full = full + shock[t]
        q = first if pruned else full
        x[t] = full
        yt = sol.gx @ full
        if second:
            yt = yt + 0.5 * (sol.gxx @ q) @ q + 0.5 * sol.gss
        y[t] = yt
    return x + sol.xs, y + sol.ys
