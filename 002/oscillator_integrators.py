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
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

from ccompiler import CSharedLibraryCompiler


def load_solver_library():
    """Compiles solver/solver.c and configures ctypes prototypes for 1D integrators."""
    solver_c_path = os.path.join(os.path.dirname(__file__), "solver", "solver.c")
    compiler = CSharedLibraryCompiler(source_file=solver_c_path)
    lib_path = compiler.compile()
    lib = cdll.LoadLibrary(lib_path)

    # Every 1D integrator in solver.c expects contiguous float64 output arrays
    # of length (n_steps + 1): index 0 holds the initial state, index n_steps holds t_max.
    f64_ptr = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    sig_1d = [
        c_double,  # x0
        c_double,  # v0
        c_double,  # k
        c_double,  # m
        c_double,  # alpha (Duffing anharmonicity)
        c_double,  # dt
        c_int,     # n_steps
        f64_ptr,   # x_out (length n_steps + 1)
        f64_ptr,   # v_out (length n_steps + 1)
    ]

    for fn_name in ("integrate_euler_1d", "integrate_verlet_1d", "integrate_rk4_1d"):
        fn = getattr(lib, fn_name)
        fn.argtypes = sig_1d
        fn.restype = None

    return lib


def simulate_1d_oscillator_c(
    lib,
    method: str,
    x0: float,
    v0: float,
    k: float,
    m: float,
    alpha: float,
    dt: float,
    n_steps: int,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Convenience wrapper around the compiled C 1D integrators (`euler`, `verlet`, `rk4`).
    Allocates contiguous float64 NumPy buffers of length (n_steps + 1) and runs C in one call.
    """
    fn_map = {
        "euler": lib.integrate_euler_1d,
        "verlet": lib.integrate_verlet_1d,
        "rk4": lib.integrate_rk4_1d,
    }
    if method not in fn_map:
        raise ValueError(f"Unknown method '{method}'. Choose from {list(fn_map)}.")

    x_out = np.zeros(n_steps + 1, dtype=np.float64)
    v_out = np.zeros(n_steps + 1, dtype=np.float64)
    fn_map[method](x0, v0, k, m, alpha, dt, n_steps, x_out, v_out)
    return x_out, v_out


def total_energy_1d(
    x: np.ndarray,
    v: np.ndarray,
    k: float = 1.0,
    m: float = 1.0,
    alpha: float = 0.0,
) -> np.ndarray:
    """Total mechanical energy E = 1/2 m v^2 + 1/2 k x^2 + 1/4 m alpha x^4."""
    return 0.5 * m * v**2 + 0.5 * k * x**2 + 0.25 * m * alpha * x**4


def run_oscillator_comparison(save_path: str = "oscillator_stability.png") -> None:
    lib = load_solver_library()

    # Physical parameters: m=1, k=1 (omega_0 = 1 rad/s, period T = 2*pi), alpha=0 (harmonic)
    x0, v0 = 1.0, 0.0
    k, m, alpha = 1.0, 1.0, 0.0
    dt = 0.04
    n_steps = 2500  # t_max = 100 s (~16 periods)
    t_grid = np.linspace(0.0, n_steps * dt, n_steps + 1)

    E0 = float(total_energy_1d(np.array([x0]), np.array([v0]), k, m, alpha)[0])

    # Call compiled C functions via our clean wrapper
    x_euler, v_euler = simulate_1d_oscillator_c(lib, "euler", x0, v0, k, m, alpha, dt, n_steps)
    x_verlet, v_verlet = simulate_1d_oscillator_c(lib, "verlet", x0, v0, k, m, alpha, dt, n_steps)
    x_rk4, v_rk4 = simulate_1d_oscillator_c(lib, "rk4", x0, v0, k, m, alpha, dt, n_steps)

    # Call scipy.integrate.solve_ivp (RK45) for reference
    def osc_rhs(t: float, y: np.ndarray) -> list[float]:
        return [y[1], -(k / m) * y[0] - alpha * y[0] ** 3]

    sol_scipy = solve_ivp(
        osc_rhs,
        t_span=(0.0, n_steps * dt),
        y0=[x0, v0],
        t_eval=t_grid,
        method="RK45",
        rtol=1e-8,
        atol=1e-10,
    )

    # Compute relative energy errors |E(t) - E0| / E0
    err_euler = np.abs(total_energy_1d(x_euler, v_euler, k, m, alpha) - E0) / E0
    err_verlet = np.abs(total_energy_1d(x_verlet, v_verlet, k, m, alpha) - E0) / E0
    err_rk4 = np.abs(total_energy_1d(x_rk4, v_rk4, k, m, alpha) - E0) / E0
    err_scipy = np.abs(total_energy_1d(sol_scipy.y[0], sol_scipy.y[1], k, m, alpha) - E0) / E0

    print(f"[Oscillator] Final relative energy error at t = {t_grid[-1]:.1f} s (dt = {dt}):")
    print(f"  Explicit Euler (C)   : {err_euler[-1]:.3e} (UNSTABLE - spirals outward)")
    print(f"  Velocity Verlet (C)  : {np.max(err_verlet):.3e} (SYMPLECTIC - bounded oscillation)")
    print(f"  RK4 (C)              : {err_rk4[-1]:.3e}")
    print(f"  SciPy solve_ivp RK45 : {err_scipy[-1]:.3e}")

    # Plot Phase Space and Energy Drift
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)

    n_show = 500
    ax1.plot(x_euler[:n_show], v_euler[:n_show], "r--", lw=1.2, alpha=0.8, label="Explicit Euler (C, first 20 s)")
    ax1.plot(x_verlet, v_verlet, color="#1f77b4", lw=2.0, label="Velocity Verlet (C)")
    ax1.plot(x_rk4, v_rk4, color="#2ca02c", ls=":", lw=2.0, label="RK4 (C)")
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel(r"Position $x$", fontsize=11)
    ax1.set_ylabel(r"Velocity $v = \dot{x}$", fontsize=11)
    ax1.set_title("Phase Space Trajectory $(x, v)$", fontsize=12)
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper right")

    ax2.semilogy(t_grid, np.maximum(err_euler, 1e-16), "r--", lw=1.5, label="Explicit Euler (C)")
    ax2.semilogy(t_grid, np.maximum(err_verlet, 1e-16), color="#1f77b4", lw=1.5, alpha=0.85, label="Velocity Verlet (C, symplectic)")
    ax2.semilogy(t_grid, np.maximum(err_rk4, 1e-16), color="#2ca02c", lw=1.8, label="RK4 (C)")
    ax2.semilogy(t_grid, np.maximum(err_scipy, 1e-16), color="purple", lw=1.5, ls="-.", label="SciPy solve_ivp (RK45, rtol=1e-8)")
    ax2.set_xlabel(r"Time $t$ [s]", fontsize=11)
    ax2.set_ylabel(r"Relative Energy Error $|E(t) - E_0| / E_0$", fontsize=11)
    ax2.set_title(rf"Numerical Stability & Energy Conservation ($\Delta t = {dt}$)", fontsize=12)
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(loc="lower right")

    fig.savefig(save_path, dpi=160)
    print(f"[Oscillator] Saved comparison plot to {save_path}")


if __name__ == "__main__":
    run_oscillator_comparison()
    if "--no-show" not in sys.argv:
        plt.show()
