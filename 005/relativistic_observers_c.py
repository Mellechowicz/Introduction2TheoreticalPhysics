"""
Laboratory Class 005 — Compiled C Relativistic Pushers & Multi-Observer Boosts (ctypes)
=======================================================================================
Compiles `solver/lorentz_pusher.c` via `../002/ccompiler.py` (`gcc -O3 -shared -fPIC`)
and provides plain-NumPy wrappers for:
  1. `simulate_lorentz_c(...)`         — Coordinate-time Boris (volume-preserving) or RK4,
  2. `simulate_covariant_tau_c(...)`   — Manifestly covariant proper-time (tau) 4-vector RK4
                                         sharing the exact same tau grid across all observers,
  3. `boost_4vec_trajectory_c(...)`    — Compiled C Lorentz transformation of 4-positions &
                                         4-velocities `(x^mu, u^mu)`.
"""

import os
import sys
import time
from ctypes import c_double, c_int, cdll
import numpy as np
import matplotlib
if "--no-show" in sys.argv or not os.environ.get("DISPLAY"):
    matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "004")))

from ccompiler import CSharedLibraryCompiler
from field_tensor_and_lorentz_boost import boost_em_fields, boost_velocity, lorentz_boost_matrix
from relativistic_em_scipy import integrate_em_scipy


def load_lorentz_c_library():
    """Compiles solver/lorentz_pusher.c and binds ctypes argtypes for all C routines."""
    c_path = os.path.join(os.path.dirname(__file__), "solver", "lorentz_pusher.c")
    lib_path = CSharedLibraryCompiler(source_file=c_path).compile()
    lib = cdll.LoadLibrary(lib_path)

    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    f64_2d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")

    coord_args = [f64_1d, f64_1d, c_double, c_double, c_double, f64_1d, f64_1d, c_double, c_int, f64_2d, f64_1d]
    lib.integrate_lorentz_rk4.argtypes = coord_args
    lib.integrate_lorentz_rk4.restype = None
    lib.integrate_lorentz_boris.argtypes = coord_args
    lib.integrate_lorentz_boris.restype = None

    lib.integrate_covariant_tau_rk4.argtypes = [
        f64_1d, f64_1d, c_double, c_double, c_double, f64_1d, f64_1d, c_double, c_int, f64_2d
    ]
    lib.integrate_covariant_tau_rk4.restype = None

    lib.boost_worldline_4vec_c.argtypes = [f64_1d, f64_2d, f64_2d, c_int]
    lib.boost_worldline_4vec_c.restype = None
    return lib


def simulate_lorentz_c(
    lib,
    r0,
    v0,
    E_vec,
    B_vec,
    dt: float,
    n_steps: int,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
    method: str = "boris",
) -> dict:
    """
    Runs the compiled C coordinate-time pusher (`method="boris"` or `"rk4"`).
    Returns dict with keys: `t`, `r`, `v`, `p`, `gamma`, `tau`.
    """
    if isinstance(n_steps, bool) or not isinstance(n_steps, (int, np.integer)) or n_steps < 0:
        raise ValueError(f"n_steps must be a non-negative integer, got {n_steps!r}.")
    n_steps = int(n_steps)
    if method not in ("boris", "rk4"):
        raise ValueError("method must be 'boris' or 'rk4'.")

    r0_arr = np.ascontiguousarray(r0, dtype=np.float64).reshape(3)
    v0_arr = np.ascontiguousarray(v0, dtype=np.float64).reshape(3)
    E_arr = np.ascontiguousarray(E_vec, dtype=np.float64).reshape(3)
    B_arr = np.ascontiguousarray(B_vec, dtype=np.float64).reshape(3)

    v0_sq = float(np.dot(v0_arr, v0_arr))
    if v0_sq >= c * c:
        raise ValueError(f"Initial speed |v0| = {np.sqrt(v0_sq):.6f} must be < c = {c}.")
    gam0 = 1.0 / np.sqrt(1.0 - v0_sq / (c * c))
    p0_arr = np.ascontiguousarray(gam0 * m * v0_arr, dtype=np.float64)

    traj = np.zeros((n_steps + 1, 6), dtype=np.float64)
    tau = np.zeros(n_steps + 1, dtype=np.float64)

    if method == "boris":
        lib.integrate_lorentz_boris(r0_arr, p0_arr, q, m, c, E_arr, B_arr, dt, n_steps, traj, tau)
    else:
        lib.integrate_lorentz_rk4(r0_arr, p0_arr, q, m, c, E_arr, B_arr, dt, n_steps, traj, tau)

    r = traj[:, 0:3]
    p = traj[:, 3:6]
    gamma = np.sqrt(1.0 + np.sum(p * p, axis=1) / ((m * c) ** 2))
    v = p / (m * gamma[:, None])
    t = np.linspace(0.0, n_steps * dt, n_steps + 1)
    return {"t": t, "r": r, "v": v, "p": p, "gamma": gamma, "tau": tau}


def simulate_covariant_tau_c(
    lib,
    r0,
    v0,
    E_vec,
    B_vec,
    dtau: float,
    n_steps: int,
    t0: float = 0.0,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
) -> dict:
    """
    Runs the compiled C manifestly covariant proper-time RK4 pusher:
        dx^mu/dtau = u^mu,   du^mu/dtau = (q/m) F^mu_alpha u^alpha.
    Returns dict with keys: `tau`, `state8`, `x4`, `u4`, `t`, `r`, `v`, `gamma`, `u_norm_sq`.
    """
    if isinstance(n_steps, bool) or not isinstance(n_steps, (int, np.integer)) or n_steps < 0:
        raise ValueError(f"n_steps must be a non-negative integer, got {n_steps!r}.")
    n_steps = int(n_steps)

    r0_arr = np.asarray(r0, dtype=np.float64).reshape(3)
    v0_arr = np.asarray(v0, dtype=np.float64).reshape(3)
    E_arr = np.ascontiguousarray(E_vec, dtype=np.float64).reshape(3)
    B_arr = np.ascontiguousarray(B_vec, dtype=np.float64).reshape(3)

    v0_sq = float(np.dot(v0_arr, v0_arr))
    if v0_sq >= c * c:
        raise ValueError(f"Initial speed |v0| = {np.sqrt(v0_sq):.6f} must be < c = {c}.")
    gam0 = 1.0 / np.sqrt(1.0 - v0_sq / (c * c))

    x0_4 = np.ascontiguousarray([c * t0, r0_arr[0], r0_arr[1], r0_arr[2]], dtype=np.float64)
    u0_4 = np.ascontiguousarray([gam0 * c, gam0 * v0_arr[0], gam0 * v0_arr[1], gam0 * v0_arr[2]], dtype=np.float64)

    state8 = np.zeros((n_steps + 1, 8), dtype=np.float64)
    lib.integrate_covariant_tau_rk4(x0_4, u0_4, q, m, c, E_arr, B_arr, dtau, n_steps, state8)

    x4 = state8[:, 0:4]
    u4 = state8[:, 4:8]
    t = x4[:, 0] / c
    r = x4[:, 1:4]
    gamma = u4[:, 0] / c
    v = u4[:, 1:4] / gamma[:, None]
    u_norm_sq = u4[:, 0] ** 2 - np.sum(u4[:, 1:4] ** 2, axis=1)
    tau = np.linspace(0.0, n_steps * dtau, n_steps + 1)

    return {
        "tau": tau,
        "state8": state8,
        "x4": x4,
        "u4": u4,
        "t": t,
        "r": r,
        "v": v,
        "gamma": gamma,
        "u_norm_sq": u_norm_sq,
    }


def boost_4vec_trajectory_c(lib, state8: np.ndarray, beta_vec) -> np.ndarray:
    """Applies the 4x4 Lorentz boost B(beta) in C to an (M, 8) array of (x^mu, u^mu)."""
    s_in = np.ascontiguousarray(state8, dtype=np.float64)
    if s_in.ndim != 2 or s_in.shape[1] != 8:
        raise ValueError(f"state8 must have shape (M, 8), got {s_in.shape}.")
    B_flat = np.ascontiguousarray(lorentz_boost_matrix(beta_vec).ravel(), dtype=np.float64)
    if len(s_in) == 0:
        return np.empty((0, 8), dtype=np.float64)
    s_out = np.zeros_like(s_in)
    lib.boost_worldline_4vec_c(B_flat, s_in, s_out, len(s_in))
    return s_out


def main() -> None:
    lib = load_lorentz_c_library()

    # Benchmark: crossed fields E = (0, 0.4, 0), B = (0, 0, 1), rest start, t_end = 40
    E_S = np.array([0.0, 0.4, 0.0])
    B_S = np.array([0.0, 0.0, 1.0])
    r0 = np.array([0.0, 0.0, 0.0])
    v0 = np.array([0.0, 0.0, 0.0])
    t_end = 40.0
    dt = 0.005
    n_steps = int(round(t_end / dt))
    t_eval = np.linspace(0.0, t_end, n_steps + 1)

    # 1. SciPy DOP853 reference
    t0 = time.perf_counter()
    sol_sp = integrate_em_scipy(r0, v0, E_S, B_S, t_span=(0.0, t_end), t_eval=t_eval)
    t_scipy = time.perf_counter() - t0

    # 2. C Boris (warm-up + averaged timing)
    res_boris = simulate_lorentz_c(lib, r0, v0, E_S, B_S, dt=dt, n_steps=n_steps, method="boris")
    t0 = time.perf_counter()
    for _ in range(20):
        res_boris = simulate_lorentz_c(lib, r0, v0, E_S, B_S, dt=dt, n_steps=n_steps, method="boris")
    t_boris = (time.perf_counter() - t0) / 20.0
    pos_diff = float(np.max(np.linalg.norm(res_boris["r"] - sol_sp["r"], axis=1)))

    # 3. Covariant proper-time C covariance test (S -> drift frame S' with beta_x = 0.4)
    dtau, n_tau = 0.005, 6000
    beta = np.array([0.4, 0.0, 0.0])
    res_tau_S = simulate_covariant_tau_c(lib, r0, v0, E_S, B_S, dtau=dtau, n_steps=n_tau)
    boosted_8 = boost_4vec_trajectory_c(lib, res_tau_S["state8"], beta)

    E_p, B_p = boost_em_fields(E_S, B_S, beta)
    v0_p = boost_velocity(v0, beta)
    res_tau_Sp = simulate_covariant_tau_c(lib, r0, v0_p, E_p, B_p, dtau=dtau, n_steps=n_tau)

    cov_err = float(np.max(np.linalg.norm(boosted_8[:, 0:4] - res_tau_Sp["x4"], axis=1)))
    mass_shell_err = float(np.max(np.abs(res_tau_S["u_norm_sq"] - 1.0)))

    print("=== Compiled C Relativistic Pushers & Covariant Check (Lab 005) ===")
    print(f"  SciPy DOP853 ({n_steps} pts)  : {t_scipy * 1e3:7.2f} ms")
    print(f"  C Boris ({n_steps} steps)     : {t_boris * 1e3:7.3f} ms  ({t_scipy / t_boris:.1f}x faster)")
    print(f"  Max |r_Boris - r_SciPy|       : {pos_diff:.3e}")
    print(f"  4-vector covariance error     : {cov_err:.3e}  (identical proper-time grid!)")
    print(f"  Mass-shell |u_mu u^mu - c^2|  : {mass_shell_err:.3e}")

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)

    axes[0].plot(res_tau_S["r"][:, 0], res_tau_S["r"][:, 1], color="#3333b2", lw=2.0)
    axes[0].set_xlabel(r"$x$ (lab $S$)")
    axes[0].set_ylabel(r"$y$ (lab $S$)")
    axes[0].set_title(r"Lab $S$: $\mathbf{E}=(0,0.4,0),\,\mathbf{B}=(0,0,1)$")
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(boosted_8[:, 1], boosted_8[:, 2], color="#3333b2", lw=2.4, label=r"$\Lambda x_S(\tau)$ (boosted)")
    axes[1].plot(res_tau_Sp["r"][:, 0], res_tau_Sp["r"][:, 1], color="#bc2c65", lw=1.7, ls="--", label="Direct C in $S'$")
    axes[1].set_aspect("equal", adjustable="box")
    axes[1].set_xlabel(r"$x'$ (drift frame $\beta_x=0.4$)")
    axes[1].set_ylabel(r"$y'$")
    axes[1].set_title(rf"Exact circle in $S'$ (err $= {cov_err:.1e}$)")
    axes[1].legend(fontsize=8.5)
    axes[1].grid(True, alpha=0.3)

    axes[2].plot(res_tau_S["tau"], res_tau_S["gamma"], color="#3333b2", lw=2.0, label=r"$\gamma_S(\tau)$ (cycloid)")
    axes[2].plot(res_tau_Sp["tau"], res_tau_Sp["gamma"], color="#008000", lw=2.2, ls="--", label=r"$\gamma_{S'}(\tau)$ (const!)")
    axes[2].set_xlabel(r"Invariant proper time $\tau$")
    axes[2].set_ylabel(r"Lorentz factor $\gamma$")
    axes[2].set_title(rf"Energy in $S$ vs $S'$ (C speedup: {t_scipy / t_boris:.0f}x)")
    axes[2].legend(fontsize=8.8)
    axes[2].grid(True, alpha=0.3)

    out_path = "relativistic_c_benchmark.png"
    fig.savefig(out_path, dpi=160, facecolor="white")
    print(f"[Lab 005] Saved benchmark figure to {out_path}")
    if "--no-show" not in sys.argv and os.environ.get("DISPLAY"):
        plt.show()


if __name__ == "__main__":
    main()
