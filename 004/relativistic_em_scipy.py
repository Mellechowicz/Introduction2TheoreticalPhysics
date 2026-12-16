"""
Laboratory Class 004 — Relativistic Particle in General EM Fields Across Observers (SciPy)
==========================================================================================
Integrates the 3D relativistic Lorentz force equation in any uniform EM field (E, B):
    dr/dt = v = p / (m * gamma),    gamma = sqrt(1 + |p|^2 / (m * c)^2)
    dp/dt = q * (E + v x B)
    dtau/dt = 1 / gamma             (invariant proper time)

Demonstrates the fundamental covariance theorem of special relativity:
    "Solve in S then Lorentz-boost world-line to S'"
        ===
    "Lorentz-boost fields (E, B) & initial conditions to S' then solve directly in S'"
"""

import os
import sys
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
if "--no-show" in sys.argv or not os.environ.get("DISPLAY"):
    matplotlib.use("Agg")
import matplotlib.pyplot as plt

from field_tensor_and_lorentz_boost import (
    boost_em_fields,
    boost_velocity,
    boost_worldline,
    field_invariants,
    lorentz_boost_matrix,
)


def integrate_em_scipy(
    r0,
    v0,
    E_vec,
    B_vec,
    t_span: tuple[float, float] = (0.0, 20.0),
    t_eval: np.ndarray | None = None,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
    rtol: float = 1e-10,
    atol: float = 1e-12,
) -> dict:
    """
    Integrates a relativistic charge in uniform (E, B) using `scipy.integrate.solve_ivp`
    (`DOP853`), simultaneously tracking invariant proper time tau(t).
    """
    r0_arr = np.asarray(r0, dtype=np.float64).reshape(3)
    v0_arr = np.asarray(v0, dtype=np.float64).reshape(3)
    E = np.asarray(E_vec, dtype=np.float64).reshape(3)
    B = np.asarray(B_vec, dtype=np.float64).reshape(3)

    v0_sq = float(np.dot(v0_arr, v0_arr))
    if v0_sq >= c * c:
        raise ValueError(f"Initial speed |v0| = {np.sqrt(v0_sq):.6f} must be < c = {c}.")
    gam0 = 1.0 / np.sqrt(1.0 - v0_sq / (c * c))
    p0_arr = gam0 * m * v0_arr
    y0 = np.concatenate([r0_arr, p0_arr, [0.0]])

    mc = m * c

    def rhs(t_val: float, state: np.ndarray) -> np.ndarray:
        p = state[3:6]
        gamma = np.sqrt(1.0 + np.dot(p, p) / (mc * mc))
        v = p / (m * gamma)
        dp_dt = q * (E + np.cross(v, B))
        return np.array([v[0], v[1], v[2], dp_dt[0], dp_dt[1], dp_dt[2], 1.0 / gamma])

    if t_eval is None:
        t_eval = np.linspace(t_span[0], t_span[1], 1200)

    sol = solve_ivp(rhs, t_span, y0, method="DOP853", t_eval=t_eval, rtol=rtol, atol=atol)
    r = sol.y[0:3].T
    p = sol.y[3:6].T
    tau = sol.y[6]
    gamma = np.sqrt(1.0 + np.sum(p * p, axis=1) / (mc * mc))
    v = p / (m * gamma[:, None])
    # Mechanical + electrostatic energy: gamma*m*c^2 - q*(E . r)
    energy = gamma * m * c * c - q * (r @ E)

    return {
        "t": sol.t,
        "r": r,
        "v": v,
        "p": p,
        "gamma": gamma,
        "tau": tau,
        "energy": energy,
    }
