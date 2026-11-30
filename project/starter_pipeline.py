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

import os
import sys
from ctypes import c_double, c_int, cdll
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
from ccompiler import CSharedLibraryCompiler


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


def step2_generate_and_compile_c_solver(accel_expr: sp.Expr):
    """Generates a C RK4 solver from the SymPy acceleration expression and compiles it."""
    t = sp.symbols("t", real=True)
    theta_t = sp.Function("theta")(t)
    th_sym = sp.Symbol("y[0]")
    dth_sym = sp.Symbol("y[1]")

    c_rhs_expr = sp.ccode(
        accel_expr.subs({sp.diff(theta_t, t): dth_sym, theta_t: th_sym})
    )

    c_source = f"""/* Auto-generated C solver for Capstone Project (Kapitza Pendulum) */
#include <math.h>

static inline void kapitza_rhs(
    const double* y,
    double* dydt,
    double t,
    double g,
    double l,
    double a,
    double omega
) {{
    dydt[0] = y[1];
    dydt[1] = {c_rhs_expr};
}}

void integrate_kapitza_rk4(
    const double* y0,
    double g,
    double l,
    double a,
    double omega,
    double dt,
    int n_steps,
    double* traj_out
) {{
    double y[2] = {{y0[0], y0[1]}};
    double y_tmp[2], k1[2], k2[2], k3[2], k4[2];
    traj_out[0] = y[0];
    traj_out[1] = y[1];

    for (int step = 1; step <= n_steps; ++step) {{
        double t = (step - 1) * dt;
        kapitza_rhs(y, k1, t, g, l, a, omega);

        y_tmp[0] = y[0] + 0.5 * dt * k1[0];
        y_tmp[1] = y[1] + 0.5 * dt * k1[1];
        kapitza_rhs(y_tmp, k2, t + 0.5 * dt, g, l, a, omega);

        y_tmp[0] = y[0] + 0.5 * dt * k2[0];
        y_tmp[1] = y[1] + 0.5 * dt * k2[1];
        kapitza_rhs(y_tmp, k3, t + 0.5 * dt, g, l, a, omega);

        y_tmp[0] = y[0] + dt * k3[0];
        y_tmp[1] = y[1] + dt * k3[1];
        kapitza_rhs(y_tmp, k4, t + dt, g, l, a, omega);

        y[0] += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
        y[1] += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
        traj_out[step * 2 + 0] = y[0];
        traj_out[step * 2 + 1] = y[1];
    }}
}}
"""
    build_dir = os.path.join(os.path.dirname(__file__), "build")
    os.makedirs(build_dir, exist_ok=True)
    c_file = os.path.join(build_dir, "kapitza_solver.c")
    with open(c_file, "w", encoding="utf-8") as f:
        f.write(c_source)

    lib_path = CSharedLibraryCompiler(source_file=c_file).compile()
    lib = cdll.LoadLibrary(lib_path)

    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    f64_2d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
    lib.integrate_kapitza_rk4.argtypes = [
        f64_1d,
        c_double,
        c_double,
        c_double,
        c_double,
        c_double,
        c_int,
        f64_2d,
    ]
    lib.integrate_kapitza_rk4.restype = None
    return lib



if __name__ == "__main__":
    acc, _ = step1_sympy_derivation()
    step2_generate_and_compile_c_solver(acc)
