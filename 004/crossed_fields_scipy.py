"""
Laboratory Class 004 — Relativistic Charged Particle in Crossed E and B Fields (SciPy)
======================================================================================
Demonstrates the three physical regimes from Lecture 009, Slide 10 for E perpendicular to B:
  1. E < c*B (B^2 - E^2/c^2 > 0): Bounded cycloid E x B drift at v_d = (E x B) / B^2,
  2. E = c*B (B^2 - E^2/c^2 = 0): Null / light-like threshold,
  3. E > c*B (B^2 - E^2/c^2 < 0): Unbounded relativistic electric acceleration (|v| -> c).

Also provides helper functions `integrate_crossed_fields_scipy(..., v0=...)` and
`lorentz_boost_trajectory_x(...)` used directly in Problems 1 and 2.
"""

import sys
from typing import Sequence
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


def velocity_to_momentum(v0: Sequence[float] | np.ndarray, m: float = 1.0, c: float = 1.0) -> np.ndarray:
    """Converts initial 3D velocity `v0` (|v0| < c) into relativistic momentum p0 = gamma * m * v0."""
    v_arr = np.asarray(v0, dtype=float)
    v_sq = float(np.dot(v_arr, v_arr))
    if v_sq >= c**2:
        raise ValueError(f"Initial speed |v0| = {np.sqrt(v_sq):.4f} must be strictly below c = {c}!")
    gamma0 = 1.0 / np.sqrt(1.0 - v_sq / c**2)
    return gamma0 * m * v_arr


def integrate_crossed_fields_scipy(
    r0: Sequence[float] | np.ndarray = (0.0, 0.0, 0.0),
    v0: Sequence[float] | np.ndarray = (0.0, 0.0, 0.0),
    E_vec: Sequence[float] | np.ndarray = (0.0, 0.45, 0.0),
    B_vec: Sequence[float] | np.ndarray = (0.0, 0.0, 1.0),
    t_max: float = 30.0,
    n_eval: int = 2000,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
) -> dict:
    """
    Integrates 3D relativistic motion dr/dt = p/(m*gamma), dp/dt = q*(E + v x B)
    starting from position `r0` and 3D velocity `v0` (|v0| < c) using SciPy DOP853.
    Returns dictionary with keys: `"t"`, `"r"`, `"v"`, `"p"`, `"gamma"`.
    """
    E_arr = np.asarray(E_vec, dtype=float)
    B_arr = np.asarray(B_vec, dtype=float)
    p0_arr = velocity_to_momentum(v0, m=m, c=c)

    def lorentz_rhs(t: float, state: np.ndarray) -> np.ndarray:
        p = state[3:6]
        gamma = np.sqrt(1.0 + np.dot(p, p) / (m * c) ** 2)
        v = p / (m * gamma)
        dp_dt = q * (E_arr + np.cross(v, B_arr))
        return np.concatenate([v, dp_dt])

    y0 = np.concatenate([np.asarray(r0, dtype=float), p0_arr])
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


def lorentz_boost_trajectory_x(
    t: np.ndarray,
    r: np.ndarray,
    beta: float,
    c: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Applies a Lorentz boost along +x with dimensionless velocity `beta = V / c` (|beta| < 1)
    to world-line coordinates (t, r = [x, y, z]) (Lecture 005 Slide 12 & Lecture 006 Slide 3):
      c * t' = gamma_B * (c * t - beta * x)
      x'     = gamma_B * (x - beta * c * t)
      y' = y,  z' = z.
    Returns `(t_prime, r_prime)`.
    """
    if abs(beta) >= 1.0:
        raise ValueError("Lorentz boost requires |beta| < 1.")
    gamma_B = 1.0 / np.sqrt(1.0 - beta**2)
    t_prime = gamma_B * (t - (beta / c) * r[:, 0])
    r_prime = r.copy()
    r_prime[:, 0] = gamma_B * (r[:, 0] - beta * c * t)
    return t_prime, r_prime


def run_three_regimes_demo(save_path: str = "crossed_fields_regimes.png") -> None:
    q, m, c, Bz = 1.0, 1.0, 1.0, 1.0
    regimes = [
        (0.45, r"Magnetic regime $E_y/(cB_z) = 0.45 < 1$ ($\mathbf{E}\times\mathbf{B}$ drift)", "#1f77b4"),
        (1.00, r"Critical threshold $E_y/(cB_z) = 1.00$ ($E = cB$)", "#ff7f0e"),
        (1.25, r"Electric regime $E_y/(cB_z) = 1.25 > 1$ (runaway)", "#d62728"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.8), constrained_layout=True)
    drift_res = None

    for Ey, label, col in regimes:
        res = integrate_crossed_fields_scipy(
            r0=[0.0, 0.0, 0.0],
            v0=[0.0, 0.0, 0.0],
            E_vec=[0.0, Ey, 0.0],
            B_vec=[0.0, 0.0, Bz],
            t_max=26.0,
            n_eval=2200,
            q=q,
            m=m,
            c=c,
        )
        if Ey < 1.0:
            drift_res = (Ey, res)

        axes[0].plot(res["r"][:, 0], res["r"][:, 1], color=col, lw=2.0, label=label)
        speed_over_c = np.linalg.norm(res["v"], axis=1) / c
        axes[1].plot(res["t"], speed_over_c, color=col, lw=2.0, label=label)

    axes[0].set_xlabel(r"$x$ (along $\mathbf{E}\times\mathbf{B}$)", fontsize=11)
    axes[0].set_ylabel(r"$y$ (along $\mathbf{E}$)", fontsize=11)
    axes[0].set_title("Trajectories from Rest Across the 3 Regimes (Lec. 009, Sl. 10)", fontsize=11.5)
    axes[0].set_ylim(-0.5, 12.0)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper left", fontsize=8.5)

    axes[1].axhline(1.0, color="black", ls="--", lw=1.2, label=r"Light-speed limit $|\mathbf{v}| = c$")
    axes[1].set_xlabel(r"Time $t$ [$m/(qB_z)$]", fontsize=11)
    axes[1].set_ylabel(r"Normalized Speed $|\mathbf{v}(t)| / c$", fontsize=11)
    axes[1].set_title(r"Relativistic Speed Saturation ($|\mathbf{v}| < c$ Always)", fontsize=11.5)
    axes[1].set_ylim(0.0, 1.06)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="lower right", fontsize=8.5)

    assert drift_res is not None
    Ey_d, res_d = drift_res
    H_tot = res_d["gamma"] * m * c**2 - q * Ey_d * res_d["r"][:, 1]
    Px_can = res_d["p"][:, 0] - q * Bz * res_d["r"][:, 1]
    err_H = np.abs(H_tot - H_tot[0])
    err_Px = np.abs(Px_can - Px_can[0])

    print("=== Crossed E and B Fields (SciPy DOP853 Verification) ===")
    print(f"  Drift regime Ey/(c*Bz) = {Ey_d:.2f}:")
    print(f"    Theoretical drift speed Ey/Bz         = {Ey_d / Bz:.4f}")
    print(f"    Max energy error |H(t) - H(0)|        = {np.max(err_H):.3e}")
    print(f"    Max canonical P_x error |Px(t)-Px(0)| = {np.max(err_Px):.3e}")

    axes[2].semilogy(res_d["t"], np.maximum(err_H, 1e-16), color="#1f77b4", lw=1.8, label=r"$|\mathcal{E}(t) - \mathcal{E}(0)|$")
    axes[2].semilogy(res_d["t"], np.maximum(err_Px, 1e-16), color="#2ca02c", ls="--", lw=1.8, label=r"$|P_x(t) - P_x(0)|$")
    axes[2].set_xlabel(r"Time $t$ [$m/(qB_z)$]", fontsize=11)
    axes[2].set_ylabel("Absolute Conservation Error", fontsize=11)
    axes[2].set_title(r"Noether Invariants Conservation ($E_y = 0.45\,cB_z$)", fontsize=11.5)
    axes[2].grid(True, which="both", alpha=0.3)
    axes[2].legend(loc="lower right", fontsize=9.5)

    fig.savefig(save_path, dpi=160)
    print(f"[Crossed Fields] Saved figure to {save_path}")


if __name__ == "__main__":
    run_three_regimes_demo()
    if "--no-show" not in sys.argv:
        plt.show()
