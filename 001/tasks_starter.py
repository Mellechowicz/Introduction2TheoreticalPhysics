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
    return H


def poisson_bracket(
    f: sp.Expr,
    g: sp.Expr,
    coords: Sequence[sp.Expr],
    momenta: Sequence[sp.Symbol],
) -> sp.Expr:
    """
    Computes the canonical Poisson bracket (Lecture 003, Slide 12 & Lecture 004, Slide 10):
        {f, g} = sum_i (df/dq_i * dg/dp_i - df/dp_i * dg/dq_i)
    """
    expr = sum(
        sp.diff(f, q) * sp.diff(g, p) - sp.diff(f, p) * sp.diff(g, q)
        for q, p in zip(coords, momenta)
    )
    return sp.simplify(expr)


def demo_atwood_and_poisson() -> None:
    """
    Reference demonstration for Task 1 & Task 3:
    Atwood machine (Lecture 004, Slide 11) and Swinging Atwood machine (Slide 12).
    """
    t = sp.symbols("t", real=True)
    m, M, g = sp.symbols("m M g", positive=True, real=True)

    # 1. Standard Atwood Machine (1 DOF: x(t))
    x = sp.Function("x")(t)
    x_dot = sp.diff(x, t)
    p_x = sp.symbols("p_x", real=True)

    L_atwood = sp.Rational(1, 2) * (m + M) * x_dot**2 + (m - M) * g * x
    el_atwood = euler_lagrange_equations(L_atwood, [x], t)[0]
    H_atwood = legendre_transform(L_atwood, [x], [p_x], t)

    print("=== Reference Demo: Atwood Machine (Lecture 004, Slide 11) ===")
    print("Lagrangian L =", L_atwood)
    print("Euler-Lagrange Eq:", el_atwood)
    print("Solved x_ddot    :", sp.solve(el_atwood, sp.diff(x, t, 2))[0])
    print("Hamiltonian H    =", H_atwood)
    print("Poisson brackets : {x, H} =", poisson_bracket(x, H_atwood, [x], [p_x]))
    print("                   {p_x, H} =", poisson_bracket(p_x, H_atwood, [x], [p_x]))

    # 2. Swinging Atwood Machine (2 DOF: r(t), theta(t) — Lecture 004, Slide 12)
    r = sp.Function("r")(t)
    theta = sp.Function("theta")(t)
    r_dot, theta_dot = sp.diff(r, t), sp.diff(theta, t)
    p_r, p_theta = sp.symbols("p_r p_theta", real=True)

    L_swing = (
        sp.Rational(1, 2) * (M + m) * r_dot**2
        + sp.Rational(1, 2) * m * r**2 * theta_dot**2
        + m * g * r * sp.cos(theta)
        - M * g * r
    )
    el_swing = euler_lagrange_equations(L_swing, [r, theta], t)
    H_swing = legendre_transform(L_swing, [r, theta], [p_r, p_theta], t)

    print("\n=== Reference Demo: Swinging Atwood Machine (Lecture 004, Slide 12) ===")
    print("Lagrangian L =", L_swing)
    for eq in el_swing:
        sp.pprint(eq)
    print("Hamiltonian H =", H_swing)
    print("Check {p_theta, H} (is p_theta conserved?):", poisson_bracket(p_theta, H_swing, [r, theta], [p_r, p_theta]))


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    demo_atwood_and_poisson()
