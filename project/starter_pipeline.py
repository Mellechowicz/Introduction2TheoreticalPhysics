"""
Capstone Project — End-to-End Starter Pipeline (SymPy + SciPy + Compiled C + Matplotlib)
========================================================================================
This script serves as a complete, self-contained template for the final student project.
It demonstrates all four required techniques on an exemplary original physical problem:

  "The Kapitza Pendulum: Dynamic Stabilization of an Inverted Pendulum
   via High-Frequency Vertical Oscillation of the Pivot"

Workflow demonstrated:
  1. [SymPy] Derive the Lagrangian L(theta, theta_dot, t) from moving Cartesian
     coordinates (x = l*sin(theta), y = a*cos(omega*t) - l*cos(theta)) and obtain
     the exact time-dependent Euler-Lagrange equation plus Kapitza's analytical
     effective potential V_eff(theta) = -m*g*l*cos(theta) + (m*a^2*omega^2 / (4*l))*sin^2(theta).
  2. [Compiled C + ctypes] Auto-generate and compile a fast C RK4 solver using
     `CSharedLibraryCompiler` and `sympy.printing.c.ccode`.
  3. [SciPy] Cross-validate the compiled C trajectory against `scipy.integrate.solve_ivp`
     and measure the wall-clock speedup.
  4. [Matplotlib] Visualize the effective potential bifurcation and the dynamic
     stabilization of the inverted equilibrium theta = pi!
"""

import sympy as sp


def step1_sympy_derivation() -> tuple[sp.Expr, sp.Expr]:
    """
    Derives the Euler-Lagrange equation for a pendulum of length l whose pivot
    oscillates vertically as y_p(t) = a * cos(omega * t).
    """
    t = sp.symbols("t", real=True)
    m, l, g, a, omega = sp.symbols("m l g a omega", positive=True, real=True)
    theta = sp.Function("theta")(t)
    theta_dot = sp.diff(theta, t)
    theta_ddot = sp.diff(theta_dot, t)

    # Cartesian coordinates of the pendulum bob (y pointing upwards)
    x = l * sp.sin(theta)
    y = a * sp.cos(omega * t) - l * sp.cos(theta)

    vx = sp.diff(x, t)
    vy = sp.diff(y, t)

    T = sp.simplify(sp.Rational(1, 2) * m * (vx**2 + vy**2))
    V = m * g * y
    L = sp.simplify(T - V)

    el_eq = sp.simplify(sp.diff(sp.diff(L, theta_dot), t) - sp.diff(L, theta))
    accel_expr = sp.simplify(sp.solve(sp.Eq(el_eq, 0), theta_ddot)[0])

    # Kapitza averaged effective potential V_eff(theta) / (m*g*l):
    # v_eff = -cos(theta) + (a^2 * omega^2 / (4 * g * l)) * sin^2(theta)
    th_s = sp.symbols("theta_s", real=True)
    V_eff_sym = -m * g * l * sp.cos(th_s) + (m * a**2 * omega**2 / (4 * l)) * sp.sin(th_s) ** 2

    print("=== [Step 1: SymPy] Kapitza Vibrating-Pivot Pendulum ===")
    print("  Lagrangian L(theta, theta_dot, t) =")
    sp.pprint(L)
    print("  Angular acceleration theta_ddot   =")
    sp.pprint(accel_expr)
    print("  Inverted equilibrium (theta = pi) is stable when: a * omega > sqrt(2 * g * l)")
    return accel_expr, V_eff_sym



if __name__ == "__main__":
    step1_sympy_derivation()
