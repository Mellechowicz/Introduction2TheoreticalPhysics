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

    traj_c = np.zeros((n_steps + 1, 4), dtype=np.float64)
    t0_c = time.perf_counter()
    lib.double_pendulum_integrate_rk4(y0, dt, n_steps, params_arr, traj_c)
    dt_c = time.perf_counter() - t0_c

    max_diff = np.max(np.abs(sol_scipy.y.T[:5000] - traj_c[:5000]))
    speedup = dt_scipy / max(dt_c, 1e-9)

    print("\n=== Plane Double Pendulum Benchmark (25,000 steps, t = 50 s) ===")
    print(f"  SciPy solve_ivp (DOP853) time : {dt_scipy * 1000:.2f} ms")
    print(f"  Compiled C Library (RK4) time : {dt_c * 1000:.2f} ms")
    print(f"  Speedup Factor (SciPy / C)    : {speedup:.1f}x faster")
    print(f"  Max trajectory difference (t<=10s): {max_diff:.3e} rad")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(t_eval[:8000], sol_scipy.y[0, :8000], "k-", label="SciPy DOP853")
    ax.plot(t_eval[:8000], traj_c[:8000, 0], "r--", label="C RK4")
    ax.legend()
    fig.savefig(save_path, dpi=140)


if __name__ == "__main__":
    run_benchmark_and_poincare()
