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


if __name__ == "__main__":
    lib = load_lorentz_c_library()
    res = simulate_lorentz_c(lib, [0, 0, 0], [0.2, 0.1, 0.25], [0, 0.35, 0], [0, 0, 1.0], dt=0.01, n_steps=20000)
    print("Final position:", res["r"][-1], "avg v_x:", res["r"][-1, 0] / res["t"][-1])
