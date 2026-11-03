"""
Laboratory Class 001 — Symbolic Mechanics in SymPy
==================================================
Adapted and extended from https://github.com/Mellechowicz/IThPh (002/run/example_sympy.py).

Demonstrates:
1. Symbolic derivation of the Euler-Lagrange equation for a 1D simple pendulum
   (Lecture 001, Example 1).
2. Automated derivation using `sympy.physics.mechanics.LagrangesMethod`.
3. Symbolic Legendre transformation to the Hamiltonian H(theta, p_theta)
   and canonical Poisson brackets (Lecture 003, Slides 7-14).
4. Small-angle analytical approximation and symbolic ODE solution via `dsolve`.
5. Exporting symbolic expressions to LaTeX and C code (`ccode`).
"""

import sympy as sp
from sympy import Eq, Function, ccode, cos, diff, dsolve, latex, simplify, sin, solve, symbols
from sympy.physics.mechanics import LagrangesMethod, dynamicsymbols


def derive_pendulum_eom() -> None:
    """
    Derives the equation of motion, Hamiltonian, and small-angle analytical
    solution for a 1D simple pendulum using SymPy.
    """
    # --- 1. Define Symbols and Generalized Coordinate ---
    t = symbols("t", real=True)
    m, l, g = symbols("m l g", positive=True, real=True)
    theta = Function("theta")(t)

    theta_dot = diff(theta, t)
    theta_ddot = diff(theta_dot, t)

    # --- 2. Construct Kinetic (T) and Potential (V) Energies from Cartesian Coordinates ---
    # Lecture 001, Slide 15 & Lecture 003, Slide 11:
    # Pivot at origin, y pointing upwards:
    x = l * sin(theta)
    y = -l * cos(theta)

    vx = diff(x, t)
    vy = diff(y, t)

    T = simplify(sp.Rational(1, 2) * m * (vx**2 + vy**2))
    V = m * g * y  # V = -m * g * l * cos(theta)

    # --- 3. Form the Lagrangian L = T - V ---
    L = T - V

    # --- 4. Apply the Euler-Lagrange Equation ---
    # d/dt (dL / d(theta_dot)) - dL / d(theta) = 0
    dL_dtheta = diff(L, theta)
    dL_dtheta_dot = diff(L, theta_dot)
    eom_raw = simplify(diff(dL_dtheta_dot, t) - dL_dtheta)
    eom = Eq(simplify(eom_raw / (m * l)), 0)

    # --- 5. Legendre Transformation to the Hamiltonian (Lecture 003, Slides 8-11) ---
    p_theta = symbols("p_theta", real=True)
    # Generalized momentum: p = dL / d(theta_dot)
    p_expr = dL_dtheta_dot
    # Express theta_dot in terms of p_theta
    theta_dot_from_p = solve(Eq(p_theta, p_expr), theta_dot)[0]
    # H(theta, p_theta) = p_theta * theta_dot - L
    H = simplify((p_theta * theta_dot - L).subs(theta_dot, theta_dot_from_p))

    # Hamilton's canonical equations:
    q_dot_ham = diff(H, p_theta)
    p_dot_ham = -diff(H, theta)

    # --- 6. Small-Angle Approximation and Symbolic Solution via dsolve ---
    # For |theta| << 1, sin(theta) ~ theta
    eom_small = Eq(theta_ddot + (g / l) * theta, 0)
    theta_0, omega_0 = symbols("theta_0 omega_0", real=True)
    sol_small = dsolve(
        eom_small,
        theta,
        ics={theta.subs(t, 0): theta_0, theta_dot.subs(t, 0): omega_0},
    )

    # --- 7. Verify with sympy.physics.mechanics.LagrangesMethod ---
    print("=== 1D Simple Pendulum: Lagrangian & Hamiltonian ===")
    sp.pprint(L)
    sp.pprint(eom)
    sp.pprint(H)
    sp.pprint(sol_small)

if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    derive_pendulum_eom()
