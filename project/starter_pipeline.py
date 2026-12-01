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
import time
from ctypes import c_double, c_int, cdll
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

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


def run_capstone_demo(save_path: str = "kapitza_pendulum_report_fig.png") -> None:
    accel_expr, _ = step1_sympy_derivation()
    lib = step2_generate_and_compile_c_solver(accel_expr)

    # Physical parameters: g=9.81, l=1.0 => sqrt(2*g*l) = 4.429 m/s
    # Choose a = 0.08 m, omega = 80 rad/s => a*omega = 6.4 m/s > 4.429 m/s (STABLE at theta=pi!)
    g_val, l_val, a_val, omega_val = 9.81, 1.0, 0.08, 80.0
    y0 = np.array([np.pi - 0.25, 0.0], dtype=np.float64)  # Start tilted 0.25 rad from inverted top!
    dt = 0.0005
    n_steps = 20000  # t_max = 10.0 s
    t_grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    # 1. Compiled C RK4 simulation (with pivot drive ON)
    traj_c = np.zeros((n_steps + 1, 2), dtype=np.float64)
    t0_c = time.perf_counter()
    lib.integrate_kapitza_rk4(y0, g_val, l_val, a_val, omega_val, dt, n_steps, traj_c)
    dt_c = time.perf_counter() - t0_c

    # 2. Unstabilized pendulum (a = 0, pivot drive OFF)
    traj_un = np.zeros((n_steps + 1, 2), dtype=np.float64)
    lib.integrate_kapitza_rk4(y0, g_val, l_val, 0.0, omega_val, dt, n_steps, traj_un)

    # 3. Cross-validate with scipy.integrate.solve_ivp
    def kapitza_py_rhs(t_val: float, y: np.ndarray) -> list[float]:
        return [
            y[1],
            -(g_val - a_val * omega_val**2 * np.cos(omega_val * t_val)) * np.sin(y[0]) / l_val,
        ]

    t0_py = time.perf_counter()
    sol_py = solve_ivp(
        kapitza_py_rhs,
        (0.0, n_steps * dt),
        y0,
        t_eval=t_grid,
        method="DOP853",
        rtol=1e-9,
        atol=1e-11,
    )
    dt_py = time.perf_counter() - t0_py

    max_diff = np.max(np.abs(sol_py.y[0] - traj_c[:, 0]))
    print(f"\n=== [Step 3: SciPy vs. Compiled C Benchmark] ===")
    print(f"  SciPy solve_ivp (DOP853) time : {dt_py * 1000:.2f} ms")
    print(f"  Compiled C Library (RK4) time : {dt_c * 1000:.2f} ms ({dt_py / max(dt_c, 1e-9):.1f}x speedup)")
    print(f"  Max trajectory difference     : {max_diff:.3e} rad")

    # 4. Visualization in Matplotlib
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True)

    th_grid = np.linspace(-np.pi, 2.0 * np.pi, 500)
    for a_w_ratio, col, lbl in [
        (0.0, "#1f77b4", r"Unperturbed ($a\omega = 0$)"),
        (1.0, "#ff7f0e", r"Critical ($a\omega = \sqrt{2g\ell}$)"),
        (a_val * omega_val / np.sqrt(2 * g_val * l_val), "#2ca02c", r"Stabilized ($a\omega = 1.45\sqrt{2g\ell}$)"),
    ]:
        # V_eff / (m*g*l) = -cos(theta) + 0.5 * (a*omega / sqrt(2*g*l))^2 * sin^2(theta)
        v_eff = -np.cos(th_grid) + 0.5 * (a_w_ratio**2) * np.sin(th_grid) ** 2
        ax1.plot(th_grid, v_eff, color=col, lw=2.2, label=lbl)

    ax1.axvline(np.pi, color="gray", ls=":", lw=1.3, label=r"Inverted position $\theta = \pi$")
    ax1.set_xticks([-np.pi, 0, np.pi, 2 * np.pi], [r"$-\pi$", r"$0$", r"$\pi$", r"$2\pi$"])
    ax1.set_xlabel(r"Angle $\theta$ [rad]", fontsize=11)
    ax1.set_ylabel(r"Effective Potential $V_{\mathrm{eff}}(\theta) / (mg\ell)$", fontsize=11)
    ax1.set_title("Kapitza Effective Potential & Dynamic Stabilization", fontsize=12)
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="lower left", fontsize=9)

    ax2.plot(t_grid, traj_c[:, 0], color="#2ca02c", lw=1.8, label=r"Driven pivot ($a=0.08\text{ m}, \omega=80\text{ s}^{-1}$)")
    ax2.plot(t_grid, traj_un[:, 0], color="crimson", lw=1.5, ls="--", alpha=0.8, label=r"Static pivot ($a=0$, falls down)")
    ax2.axhline(np.pi, color="black", ls=":", lw=1.2, label=r"Inverted top $\theta = \pi$")
    ax2.set_xlabel(r"Time $t$ [s]", fontsize=11)
    ax2.set_ylabel(r"Angle $\theta(t)$ [rad]", fontsize=11)
    ax2.set_title(r"Dynamic Stabilization Near $\theta = \pi$ (SciPy & C Verified)", fontsize=12)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="lower right", fontsize=9)

    fig.savefig(save_path, dpi=160)
    print(f"[Step 4: Matplotlib] Saved report figure to {save_path}")


if __name__ == "__main__":
    run_capstone_demo()
    if "--no-show" not in sys.argv:
        plt.show()
