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
    elif method == "rk4":
        lib.integrate_lorentz_rk4(r0_arr, p0_arr, q, m, c, E_arr, B_arr, dt, n_steps, traj, tau)
    else:
        raise ValueError("method must be 'boris' or 'rk4'.")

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
    B_flat = np.ascontiguousarray(lorentz_boost_matrix(beta_vec).ravel(), dtype=np.float64)
    s_in = np.ascontiguousarray(state8, dtype=np.float64)
    s_out = np.zeros_like(s_in)
    lib.boost_worldline_4vec_c(B_flat, s_in, s_out, len(s_in))
    return s_out
