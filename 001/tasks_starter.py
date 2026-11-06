"""
Laboratory Class 001 — Student Tasks Starter Script
===================================================
Provides reusable symbolic mechanics utilities (Euler-Lagrange operator,
Legendre transformation, and canonical Poisson bracket) and starter functions
for the 4 tasks in Laboratory 001.
"""

from typing import Sequence
import sympy as sp


def euler_lagrange_equations(
    L: sp.Expr,
    coords: Sequence[sp.Expr],
    t: sp.Symbol,
) -> list[sp.Eq]:
    """
    Computes the Euler-Lagrange equations d/dt(dL/dq_dot_i) - dL/dq_i = 0
    for a sequence of generalized coordinates q_i(t).
    """
    equations = []
    for q in coords:
        q_dot = sp.diff(q, t)
        dL_dq = sp.diff(L, q)
        dL_dqdot = sp.diff(L, q_dot)
        el_expr = sp.simplify(sp.diff(dL_dqdot, t) - dL_dq)
        equations.append(sp.Eq(el_expr, 0))
    return equations


def legendre_transform(
    L: sp.Expr,
    coords: Sequence[sp.Expr],
    momenta: Sequence[sp.Symbol],
    t: sp.Symbol,
) -> sp.Expr:
    """
    Performs the symbolic Legendre transformation from L(q, q_dot, t) to H(q, p, t):
        p_i = dL / dq_dot_i,   H = sum_i (p_i * q_dot_i) - L
    """
    q_dots = [sp.diff(q, t) for q in coords]
    p_eqs = [sp.Eq(p, sp.diff(L, qd)) for p, qd in zip(momenta, q_dots)]
    sol_qdots = sp.solve(p_eqs, q_dots, dict=True)[0]

    H_raw = sum(p * qd for p, qd in zip(momenta, q_dots)) - L
    H = sp.simplify(H_raw.subs(sol_qdots))

if __name__ == "__main__":
    t = sp.symbols("t", real=True)
    x = sp.Function("x")(t)
    m, k = sp.symbols("m k", positive=True)
    L = sp.Rational(1, 2) * m * sp.diff(x, t) ** 2 - sp.Rational(1, 2) * k * x**2
    print(euler_lagrange_equations(L, [x], t))
