"""
Laboratory Class 005 — High-Speed 3D Relativistic Particle Pusher in Compiled C
===============================================================================
Compiles `solver/lorentz_pusher.c` (`liblorentz_pusher.so`) via `CSharedLibraryCompiler`
and benchmarks `SciPy` `solve_ivp` against compiled C RK4 and the volume-preserving
Relativistic Boris algorithm.
"""

import os
import sys
import time
from ctypes import c_double, c_int, cdll
from typing import Sequence
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
from ccompiler import CSharedLibraryCompiler


def load_lorentz_c_library():
    """Compiles solver/lorentz_pusher.c and binds ctypes argument prototypes."""
    c_path = os.path.join(os.path.dirname(__file__), "solver", "lorentz_pusher.c")
    lib_path = CSharedLibraryCompiler(source_file=c_path).compile()
    lib = cdll.LoadLibrary(lib_path)

    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    f64_2d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")

    sig_single = [
        f64_1d,    # r0[3]
        f64_1d,    # p0[3]
        c_double,  # q
        c_double,  # m
        c_double,  # c
        f64_1d,    # E_vec[3]
        f64_1d,    # B_base[3]
        c_double,  # grad_B
        c_double,  # dt
        c_int,     # n_steps
        f64_2d,    # traj_out[n_steps + 1, 6]
    ]

    lib.integrate_lorentz_rk4.argtypes = sig_single
    lib.integrate_lorentz_rk4.restype = None

    lib.integrate_lorentz_boris.argtypes = sig_single
    lib.integrate_lorentz_boris.restype = None

    lib.batch_drift_boris.argtypes = [
        f64_2d,    # r0_batch[N, 3]
        f64_2d,    # p0_batch[N, 3]
        c_int,     # n_particles
        c_double,  # q
        c_double,  # m
        c_double,  # c
        f64_1d,    # E_vec[3]
        f64_1d,    # B_base[3]
        c_double,  # grad_B
        c_double,  # dt
        c_int,     # n_steps
        f64_2d,    # r_final_out[N, 3]
    ]
    lib.batch_drift_boris.restype = None
    return lib


def simulate_lorentz_c(
    lib,
    r0: Sequence[float] | np.ndarray,
    v0: Sequence[float] | np.ndarray,
    E_vec: Sequence[float] | np.ndarray,
    B_vec: Sequence[float] | np.ndarray,
    dt: float,
    n_steps: int,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
    grad_B: float = 0.0,
    method: str = "boris",
) -> dict:
    """
    User-friendly wrapper around compiled C `integrate_lorentz_boris` and `integrate_lorentz_rk4`.
    Accepts 3D initial velocity `v0` (|v0| < c), converts to relativistic momentum `p0`,
    and returns dictionary with `"t"`, `"r"`, `"p"`, `"v"`, `"gamma"`.
    """
    r0_arr = np.ascontiguousarray(r0, dtype=np.float64)
    v0_arr = np.ascontiguousarray(v0, dtype=np.float64)
    v_sq = float(np.dot(v0_arr, v0_arr))
    if v_sq >= c**2:
        raise ValueError(f"Initial speed |v0| = {np.sqrt(v_sq):.4f} must be < c = {c}!")

    gamma0 = 1.0 / np.sqrt(1.0 - v_sq / c**2)
    p0_arr = np.ascontiguousarray(gamma0 * m * v0_arr, dtype=np.float64)
    E_arr = np.ascontiguousarray(E_vec, dtype=np.float64)
    B_arr = np.ascontiguousarray(B_vec, dtype=np.float64)

    traj = np.zeros((n_steps + 1, 6), dtype=np.float64)
    fn = lib.integrate_lorentz_boris if method == "boris" else lib.integrate_lorentz_rk4
    fn(r0_arr, p0_arr, float(q), float(m), float(c), E_arr, B_arr, float(grad_B), float(dt), int(n_steps), traj)

    r = traj[:, :3]
    p = traj[:, 3:]
    gamma = np.sqrt(1.0 + np.sum(p**2, axis=1) / (m * c) ** 2)
    v = p / (m * gamma[:, None])
    t = np.linspace(0.0, n_steps * dt, n_steps + 1)
    return {"t": t, "r": r, "p": p, "v": v, "gamma": gamma}


import matplotlib.pyplot as plt


def run_benchmark_and_plots(save_path: str = "lorentz_boris_benchmark.png") -> None:
    lib = load_lorentz_c_library()

    q, m, c = 1.0, 1.0, 1.0
    r0 = np.array([0.0, 0.0, 0.0])
    v0 = np.array([0.25, 0.15, 0.30])
    E_vec = np.array([0.0, 0.35, 0.0])
    B_vec = np.array([0.0, 0.0, 1.0])

    # --- 1. Wall-Clock Speedup Benchmark (50,000 steps) ---
    dt = 0.005
    n_steps = 50000
    t_eval = np.linspace(0.0, n_steps * dt, n_steps + 1)

    v_sq = float(np.dot(v0, v0))
    p0 = (1.0 / np.sqrt(1.0 - v_sq / c**2)) * m * v0

    def scipy_rhs(t_val: float, state: np.ndarray) -> np.ndarray:
        p = state[3:6]
        gam = np.sqrt(1.0 + np.dot(p, p) / (m * c) ** 2)
        v = p / (m * gam)
        return np.concatenate([v, q * (E_vec + np.cross(v, B_vec))])

    t0 = time.perf_counter()
    sol_sp = solve_ivp(
        scipy_rhs,
        (0.0, n_steps * dt),
        np.concatenate([r0, p0]),
        t_eval=t_eval,
        method="DOP853",
        rtol=1e-9,
        atol=1e-11,
    )
    dt_scipy = time.perf_counter() - t0

    t0 = time.perf_counter()
    res_boris = simulate_lorentz_c(lib, r0, v0, E_vec, B_vec, dt, n_steps, q, m, c, method="boris")
    dt_boris = time.perf_counter() - t0

    t0 = time.perf_counter()
    res_rk4 = simulate_lorentz_c(lib, r0, v0, E_vec, B_vec, dt, n_steps, q, m, c, method="rk4")
    dt_rk4 = time.perf_counter() - t0

    speedup = dt_scipy / max(dt_boris, 1e-9)
    max_diff = np.max(np.abs(sol_sp.y[:3].T - res_boris["r"]))

    print("\n=== 3D Relativistic Lorentz Pusher Benchmark (50,000 steps) ===")
    print(f"  SciPy solve_ivp (DOP853)      : {dt_scipy * 1000:.2f} ms")
    print(f"  Compiled C RK4                : {dt_rk4 * 1000:.2f} ms")
    print(f"  Compiled C Relativistic Boris : {dt_boris * 1000:.2f} ms ({speedup:.1f}x faster than SciPy)")
    print(f"  Max position diff (SciPy vs Boris): {max_diff:.3e}")

    # --- 2. Long-Time Coarse-Step Stability (Boris vs RK4) ---
    dt_coarse = 0.15
    n_coarse = 40000
    res_b_long = simulate_lorentz_c(lib, r0, [0.55, 0.0, 0.2], [0.0, 0.30, 0.0], B_vec, dt_coarse, n_coarse, method="boris")
    res_r_long = simulate_lorentz_c(lib, r0, [0.55, 0.0, 0.2], [0.0, 0.30, 0.0], B_vec, dt_coarse, n_coarse, method="rk4")

    H_b = res_b_long["gamma"] * m * c**2 - q * 0.30 * res_b_long["r"][:, 1]
    H_r = res_r_long["gamma"] * m * c**2 - q * 0.30 * res_r_long["r"][:, 1]
    err_b = np.abs(H_b - H_b[0]) / H_b[0]
    err_r = np.abs(H_r - H_r[0]) / H_r[0]

    # --- 3. 24-Particle Ensemble Universal Drift Check in Compiled C ---
    n_ens = 24
    angles = np.linspace(0.0, 2.0 * np.pi, n_ens, endpoint=False)
    speeds = np.linspace(0.10, 0.75, n_ens)
    r0_batch = np.zeros((n_ens, 3), dtype=np.float64)
    p0_batch = np.zeros((n_ens, 3), dtype=np.float64)
    for k_idx in range(n_ens):
        vk = np.array([speeds[k_idx] * np.cos(angles[k_idx]), speeds[k_idx] * np.sin(angles[k_idx]), 0.0])
        gk = 1.0 / np.sqrt(1.0 - np.dot(vk, vk) / c**2)
        p0_batch[k_idx] = gk * m * vk

    r_final = np.zeros((n_ens, 3), dtype=np.float64)
    dt_ens, steps_ens = 0.01, 20000  # T_ens = 200.0
    lib.batch_drift_boris(r0_batch, p0_batch, n_ens, q, m, c, E_vec, B_vec, 0.0, dt_ens, steps_ens, r_final)
    avg_vx_ens = r_final[:, 0] / (dt_ens * steps_ens)

    # --- Plot 3-Panel Summary Figure ---
    fig = plt.figure(figsize=(15.5, 4.9), constrained_layout=True)
    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    ax2 = fig.add_subplot(1, 3, 2)
    ax3 = fig.add_subplot(1, 3, 3)

    n_plot3d = 8000
    ax1.plot(
        sol_sp.y[0, :n_plot3d],
        sol_sp.y[1, :n_plot3d],
        sol_sp.y[2, :n_plot3d],
        "k-",
        lw=2.0,
        label="SciPy DOP853",
    )
    ax1.plot(
        res_boris["r"][:n_plot3d, 0],
        res_boris["r"][:n_plot3d, 1],
        res_boris["r"][:n_plot3d, 2],
        "r--",
        lw=1.3,
        label=f"Compiled C Boris ({speedup:.0f}x faster)",
    )
    ax1.set_xlabel(r"$x$ (drift)")
    ax1.set_ylabel(r"$y$")
    ax1.set_zlabel(r"$z$")
    ax1.set_title(r"3D Helical $\mathbf{E}\times\mathbf{B}$ Trajectory", fontsize=11.5)
    ax1.legend(loc="upper left", fontsize=8.5)

    ax2.semilogy(res_r_long["t"][::20], np.maximum(err_r[::20], 1e-16), color="#d62728", lw=1.6, label="RK4 in C (secular drift)")
    ax2.semilogy(res_b_long["t"][::20], np.maximum(err_b[::20], 1e-16), color="#1f77b4", lw=1.5, alpha=0.85, label="Relativistic Boris in C (bounded)")
    ax2.set_xlabel(r"Time $t$ [$m/(qB_z)$]", fontsize=11)
    ax2.set_ylabel(r"Relative Energy Error $|\mathcal{E}(t) - \mathcal{E}_0| / \mathcal{E}_0$", fontsize=11)
    ax2.set_title(rf"Long-Term Energy Conservation ($\Delta t = {dt_coarse}$)", fontsize=11.5)
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(loc="lower right", fontsize=9)

    ax3.scatter(speeds, avg_vx_ens, color="#1f77b4", s=55, zorder=5, label="24 C-ensemble particles")
    ax3.axhline(E_vec[1] / B_vec[2], color="crimson", ls="--", lw=1.8, label=rf"Universal $v_d = E_y/B_z = {E_vec[1]/B_vec[2]:.2f}c$")
    ax3.set_xlabel(r"Initial Speed $|\mathbf{v}_0| / c$ (varied launch angles)", fontsize=11)
    ax3.set_ylabel(r"Time-Averaged Drift $\langle v_x \rangle / c$", fontsize=11)
    ax3.set_title("Universal Guiding-Center Drift in Compiled C", fontsize=11.5)
    ax3.set_ylim(0.25, 0.45)
    ax3.grid(True, alpha=0.3)
    ax3.legend(loc="upper right", fontsize=9)

    fig.savefig(save_path, dpi=160)
    print(f"[Lorentz C Benchmark] Saved figure to {save_path}")


if __name__ == "__main__":
    run_benchmark_and_plots()
    if "--no-show" not in sys.argv:
        plt.show()
