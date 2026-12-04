"""
Laboratory Class 004 — Relativistic Charged Particle in Crossed E and B Fields (SciPy)
======================================================================================
Prototypes the 3D relativistic Lorentz force equations in (r, p) phase space:
  dr/dt = v = p / (m * gamma),   gamma = sqrt(1 + |p|^2 / (m * c)^2)
  dp/dt = q * (E + v x B)
using `scipy.integrate.solve_ivp`.
"""

import numpy as np
from scipy.integrate import solve_ivp


def integrate_crossed_fields_scipy(
    r0: np.ndarray,
    p0: np.ndarray,
    E_vec: np.ndarray,
    B_vec: np.ndarray,
    t_max: float = 30.0,
    n_eval: int = 2000,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
) -> dict:
    """Integrates relativistic particle motion in uniform E and B fields with DOP853."""
    E_arr = np.asarray(E_vec, dtype=float)
    B_arr = np.asarray(B_vec, dtype=float)

    def lorentz_rhs(t: float, state: np.ndarray) -> np.ndarray:
        p = state[3:6]
        gamma = np.sqrt(1.0 + np.dot(p, p) / (m * c) ** 2)
        v = p / (m * gamma)
        dp_dt = q * (E_arr + np.cross(v, B_arr))
        return np.concatenate([v, dp_dt])

    y0 = np.concatenate([np.asarray(r0, dtype=float), np.asarray(p0, dtype=float)])
    t_eval = np.linspace(0.0, t_max, n_eval)
    sol = solve_ivp(
        lorentz_rhs,
        t_span=(0.0, t_max),
        y0=y0,
        t_eval=t_eval,
        method="DOP853",
        rtol=1e-10,
        atol=1e-12,
    )
    r = sol.y[:3].T
    p = sol.y[3:].T
    gamma = np.sqrt(1.0 + np.sum(p**2, axis=1) / (m * c) ** 2)
    v = p / (m * gamma[:, None])
    return {"t": sol.t, "r": r, "p": p, "v": v, "gamma": gamma}


if __name__ == "__main__":
    res = integrate_crossed_fields_scipy(
        r0=np.zeros(3),
        p0=np.zeros(3),
        E_vec=np.array([0.0, 0.45, 0.0]),
        B_vec=np.array([0.0, 0.0, 1.0]),
        t_max=30.0,
    )
    print("Average drift velocity <v_x> =", res["r"][-1, 0] / res["t"][-1])
