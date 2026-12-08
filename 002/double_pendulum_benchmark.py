"""
Laboratory Class 002 — Double Pendulum: SymPy -> SciPy vs. Compiled C & Poincaré Sections
=========================================================================================
Demonstrates the complete computational theoretical physics workflow:
1. Symbolic derivation of the Plane Double Pendulum (Lecture 001, Example 3)
   using `LagrangianToC` (`sympy.physics.mechanics.LagrangesMethod`),
2. Numerical integration with `scipy.integrate.solve_ivp` (DOP853),
3. High-speed numerical integration with the compiled C library (`libsolver.so`),
4. Wall-clock speedup benchmark (SciPy vs. Compiled C),
5. Generating the Poincaré Section (q2, p2) at q1 = 0, dq1 > 0 (Lecture 003, Slide 16),
   contrasting regular quasi-periodic motion (KAM tori) with Hamiltonian chaos.
"""

import os
import sys
import time
from ctypes import c_double, c_int, cdll
from typing import Sequence
import numpy as np
import sympy as sp
from sympy.physics.mechanics import dynamicsymbols
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

from ccompiler import CSharedLibraryCompiler
from lagrangian_to_c import LagrangianToC


def build_double_pendulum_generator() -> LagrangianToC:
    """Constructs the symbolic Double Pendulum Lagrangian (Lecture 001, Slide 18)."""
    q1, q2 = dynamicsymbols("q1 q2")
    m1, m2, l1, l2, g = sp.symbols("m1 m2 l1 l2 g", positive=True, real=True)
    t_sym = dynamicsymbols._t

    x1 = l1 * sp.sin(q1)
    y1 = -l1 * sp.cos(q1)
    x2 = x1 + l2 * sp.sin(q2)
    y2 = y1 - l2 * sp.cos(q2)

    v1_sq = x1.diff(t_sym) ** 2 + y1.diff(t_sym) ** 2
    v2_sq = x2.diff(t_sym) ** 2 + y2.diff(t_sym) ** 2

    T = sp.Rational(1, 2) * m1 * v1_sq + sp.Rational(1, 2) * m2 * v2_sq
    V = m1 * g * y1 + m2 * g * y2
    return LagrangianToC(T - V, [q1, q2])


def load_double_pendulum_c_lib():
    """Compiles solver/solver.c and configures ctypes prototypes for double pendulum."""
    solver_c_path = os.path.join(os.path.dirname(__file__), "solver", "solver.c")
    compiler = CSharedLibraryCompiler(source_file=solver_c_path)
    lib_path = compiler.compile()
    lib = cdll.LoadLibrary(lib_path)

    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    f64_2d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")

    lib.double_pendulum_integrate_rk4.argtypes = [f64_1d, c_double, c_int, f64_1d, f64_2d]
    lib.double_pendulum_integrate_rk4.restype = None

    lib.double_pendulum_poincare_rk4.argtypes = [
        f64_1d,
        c_double,
        c_int,
        f64_1d,
        f64_1d,
        f64_1d,
        c_int,
    ]
    lib.double_pendulum_poincare_rk4.restype = c_int
    return lib


def simulate_double_pendulum_c(
    lib,
    y0: Sequence[float] | np.ndarray,
    dt: float,
    n_steps: int,
    params_arr: np.ndarray | None = None,
) -> np.ndarray:
    """
    Runs the compiled C RK4 double-pendulum solver and returns `traj` of shape `(n_steps + 1, 4)`,
    where columns are `[q1(t), q2(t), dq1(t), dq2(t)]`.
    Parameter order in `params_arr`: `[g, l1, l2, m1, m2]`.
    """
    if params_arr is None:
        params_arr = np.array([1.0, 1.0, 1.0, 1.0, 1.0], dtype=np.float64)
    y0_arr = np.ascontiguousarray(y0, dtype=np.float64)
    p_arr = np.ascontiguousarray(params_arr, dtype=np.float64)
    traj_c = np.zeros((n_steps + 1, 4), dtype=np.float64)
    lib.double_pendulum_integrate_rk4(y0_arr, float(dt), int(n_steps), p_arr, traj_c)
    return traj_c


def initial_state_for_energy(
    E_target: float,
    q2_0: float,
    dq2_0: float = 0.0,
    params_dict: dict[str, float] | None = None,
) -> np.ndarray | None:
    """
    Finds initial state y0 = [q1=0, q2=q2_0, dq1>0, dq2=dq2_0] on the Poincaré
    surface q1 = 0 corresponding to total mechanical energy E_target.
    """
    p = params_dict or {"g": 1.0, "l1": 1.0, "l2": 1.0, "m1": 1.0, "m2": 1.0}
    g, l1, l2, m1, m2 = p["g"], p["l1"], p["l2"], p["m1"], p["m2"]

    V0 = -(m1 + m2) * g * l1 - m2 * g * l2 * np.cos(q2_0)
    T_needed = E_target - V0
    if T_needed <= 0.0:
        return None

    A = 0.5 * (m1 + m2) * l1**2
    B = m2 * l1 * l2 * dq2_0 * np.cos(q2_0)
    C = 0.5 * m2 * l2**2 * dq2_0**2 - T_needed

    disc = B**2 - 4.0 * A * C
    if disc <= 0.0:
        return None

    dq1_0 = (-B + np.sqrt(disc)) / (2.0 * A)
    if dq1_0 <= 0.0:
        return None
    return np.array([0.0, q2_0, dq1_0, dq2_0], dtype=np.float64)


def run_benchmark_and_poincare(save_path: str = "double_pendulum_benchmark.png") -> None:
    gen = build_double_pendulum_generator()
    lib = load_double_pendulum_c_lib()

    # Dimensionless units matching Lecture 003, Slide 16: m1=m2=1, l1=l2=1, g=1
    param_dict = {"g": 1.0, "l1": 1.0, "l2": 1.0, "m1": 1.0, "m2": 1.0}
    # Parameter array sorted alphabetically: [g, l1, l2, m1, m2]
    params_arr = np.array([param_dict[c.name] for c in gen.constants], dtype=np.float64)

    # --- 1. Trajectory Benchmark: SciPy solve_ivp vs. Compiled C Library ---
    y0 = np.array([1.2, -0.8, 0.0, 0.0], dtype=np.float64)
    dt = 0.002
    n_steps = 25000  # t_max = 50.0 s
    t_eval = np.linspace(0.0, n_steps * dt, n_steps + 1)

    scipy_rhs = gen.get_scipy_rhs(param_dict)

    t0_py = time.perf_counter()
    sol_scipy = solve_ivp(
        scipy_rhs,
        t_span=(0.0, n_steps * dt),
        y0=y0,
        t_eval=t_eval,
        method="DOP853",
        rtol=1e-9,
        atol=1e-11,
    )
    dt_scipy = time.perf_counter() - t0_py

    t0_c = time.perf_counter()
    traj_c = simulate_double_pendulum_c(lib, y0, dt, n_steps, params_arr)
    dt_c = time.perf_counter() - t0_c

    max_diff = np.max(np.abs(sol_scipy.y.T[:5000] - traj_c[:5000]))
    speedup = dt_scipy / max(dt_c, 1e-9)

    print("\n=== Plane Double Pendulum Benchmark (25,000 steps, t = 50 s) ===")
    print(f"  SciPy solve_ivp (DOP853) time : {dt_scipy * 1000:.2f} ms")
    print(f"  Compiled C Library (RK4) time : {dt_c * 1000:.2f} ms")
    print(f"  Speedup Factor (SciPy / C)    : {speedup:.1f}x faster")
    print(f"  Max trajectory difference (t<=10s): {max_diff:.3e} rad")

    # --- 2. Poincaré Section via Compiled C Library (Lecture 003, Slide 16) ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

    axes[0].plot(t_eval[:10000], sol_scipy.y[0, :10000], "k-", lw=2.0, label=r"$q_1(t)$ SciPy DOP853")
    axes[0].plot(t_eval[:10000], traj_c[:10000, 0], "r--", lw=1.4, label=r"$q_1(t)$ Compiled C RK4")
    axes[0].plot(t_eval[:10000], traj_c[:10000, 1], color="#1f77b4", lw=1.3, alpha=0.85, label=r"$q_2(t)$ Compiled C RK4")
    axes[0].set_xlabel(r"Dimensionless Time $t\sqrt{g/\ell}$", fontsize=11)
    axes[0].set_ylabel(r"Angles $q_1, q_2$ [rad]", fontsize=11)
    axes[0].set_title(f"SciPy vs. Compiled C ({speedup:.0f}x Speedup)", fontsize=12)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right", fontsize=9)

    # Panel 2: Regular Poincaré Section (E = -2.5 m*g*l)
    max_cross = 500
    out_q2 = np.zeros(max_cross, dtype=np.float64)
    out_p2 = np.zeros(max_cross, dtype=np.float64)

    for q2_init in np.linspace(-0.70, 0.70, 6):
        y0_reg = initial_state_for_energy(E_target=-2.5, q2_0=q2_init, dq2_0=0.0, params_dict=param_dict)
        if y0_reg is None:
            continue
        n_c = lib.double_pendulum_poincare_rk4(y0_reg, 0.004, 150000, params_arr, out_q2, out_p2, max_cross)
        if n_c > 0:
            axes[1].scatter(out_q2[:n_c], out_p2[:n_c], s=4, alpha=0.8)

    axes[1].set_xlabel(r"$q_2$ [rad] (at $q_1 = 0, \dot{q}_1 > 0$)", fontsize=11)
    axes[1].set_ylabel(r"Canonical Momentum $p_2$", fontsize=11)
    axes[1].set_title(r"Regular Poincaré Section ($E = -2.5\,mg\ell$)", fontsize=12)
    axes[1].grid(True, alpha=0.3)

    # Panel 3: Chaotic Poincaré Section (E = -1.2 m*g*l, Lecture 003 Slide 16)
    max_cross_chaos = 900
    out_q2_c = np.zeros(max_cross_chaos, dtype=np.float64)
    out_p2_c = np.zeros(max_cross_chaos, dtype=np.float64)

    for q2_init in np.linspace(-1.5, 1.5, 5):
        y0_ch = initial_state_for_energy(E_target=-1.2, q2_0=q2_init, dq2_0=0.0, params_dict=param_dict)
        if y0_ch is None:
            continue
        n_c = lib.double_pendulum_poincare_rk4(y0_ch, 0.003, 240000, params_arr, out_q2_c, out_p2_c, max_cross_chaos)
        if n_c > 0:
            axes[2].scatter(out_q2_c[:n_c], out_p2_c[:n_c], s=3, alpha=0.75)

    axes[2].set_xlabel(r"$q_2$ [rad] (at $q_1 = 0, \dot{q}_1 > 0$)", fontsize=11)
    axes[2].set_ylabel(r"Canonical Momentum $p_2$", fontsize=11)
    axes[2].set_title(r"Chaotic Poincaré Section ($E = -1.2\,mg\ell$, Lec. 003)", fontsize=12)
    axes[2].grid(True, alpha=0.3)

    fig.savefig(save_path, dpi=160)
    print(f"[Double Pendulum] Saved benchmark & Poincaré sections to {save_path}")


if __name__ == "__main__":
    run_benchmark_and_poincare()
    if "--no-show" not in sys.argv:
        plt.show()
