"""
Laboratory Class 002 — Comparing C Integrators (Euler, Verlet, RK4) & SciPy solve_ivp
=====================================================================================
Demonstrates:
1. Compiling `solver/solver.c` into `libsolver.so` via `CSharedLibraryCompiler`,
2. Interfacing Python/NumPy arrays with C functions via `ctypes`,
3. Comparing numerical stability and energy conservation of:
   - Explicit Euler (C),
   - Symplectic Velocity Verlet (C),
   - 4th-Order Runge-Kutta RK4 (C),
   - Adaptive `scipy.integrate.solve_ivp` (RK45).
"""

import os
import sys
from ctypes import c_double, c_int, cdll
import numpy as np
import matplotlib.pyplot as plt

from ccompiler import CSharedLibraryCompiler


def load_solver_library():
    """Compiles solver/solver.c and configures ctypes prototypes for 1D integrators."""
    solver_c_path = os.path.join(os.path.dirname(__file__), "solver", "solver.c")
    compiler = CSharedLibraryCompiler(source_file=solver_c_path)
    lib_path = compiler.compile()
    lib = cdll.LoadLibrary(lib_path)

    f64_ptr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    sig_1d = [c_double, c_double, c_double, c_double, c_double, c_double, c_int, f64_ptr, f64_ptr]

    for fn_name in ("integrate_euler_1d", "integrate_verlet_1d", "integrate_rk4_1d"):
        fn = getattr(lib, fn_name)
        fn.argtypes = sig_1d
        fn.restype = None

    return lib


def run_oscillator_comparison(save_path: str = "oscillator_stability.png") -> None:
    lib = load_solver_library()

    # Physical parameters: m=1, k=1 (omega_0 = 1 rad/s, period T = 2*pi), alpha=0 (harmonic)
    x0, v0 = 1.0, 0.0
    k, m, alpha = 1.0, 1.0, 0.0
    dt = 0.04
    n_steps = 2500  # t_max = 100 s (~16 periods)
    t_grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    def total_energy(x: np.ndarray, v: np.ndarray) -> np.ndarray:
        return 0.5 * m * v**2 + 0.5 * k * x**2 + 0.25 * m * alpha * x**4

    E0 = float(total_energy(np.array([x0]), np.array([v0]))[0])

    # Allocate NumPy output buffers for C functions
    x_euler = np.zeros(n_steps + 1, dtype=np.float64)
    v_euler = np.zeros(n_steps + 1, dtype=np.float64)
    x_verlet = np.zeros(n_steps + 1, dtype=np.float64)
    v_verlet = np.zeros(n_steps + 1, dtype=np.float64)
    x_rk4 = np.zeros(n_steps + 1, dtype=np.float64)
    v_rk4 = np.zeros(n_steps + 1, dtype=np.float64)

    # Call compiled C functions
    lib.integrate_euler_1d(x0, v0, k, m, alpha, dt, n_steps, x_euler, v_euler)
    lib.integrate_verlet_1d(x0, v0, k, m, alpha, dt, n_steps, x_verlet, v_verlet)
    lib.integrate_rk4_1d(x0, v0, k, m, alpha, dt, n_steps, x_rk4, v_rk4)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(x_euler[:400], v_euler[:400], "r--", label="Euler")
    ax.plot(x_verlet, v_verlet, "b-", label="Verlet")
    ax.plot(x_rk4, v_rk4, "g:", label="RK4")
    ax.legend()
    fig.savefig(save_path, dpi=120)


if __name__ == "__main__":
    run_oscillator_comparison()
