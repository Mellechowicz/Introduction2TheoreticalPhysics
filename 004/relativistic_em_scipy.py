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


def compare_in_observer_frame(
    r0,
    v0,
    E_vec,
    B_vec,
    beta_vec,
    t_max: float = 20.0,
    n_eval: int = 1200,
    q: float = 1.0,
    m: float = 1.0,
    c: float = 1.0,
) -> dict:
    """
    Tests relativistic covariance between lab frame S and observer S' (velocity beta_vec * c):
      1. Solves in S on [0, t_max],
      2. Boosts the world-line (c*t, r) to S' -> (t_p, r_p_boosted),
      3. Boosts (E, B) -> (E', B') and initial state (r0, v0) -> (r0', v0'), then solves
         directly in S' at the exact same observer timestamps `t_eval = t_p`.
    Returns both trajectories and discrepancy metrics (position, proper time, invariants).
    """
    t_eval_S = np.linspace(0.0, t_max, n_eval)
    sol_S = integrate_em_scipy(r0, v0, E_vec, B_vec, t_span=(0.0, t_max), t_eval=t_eval_S, q=q, m=m, c=c)

    t_p, r_p_boost, v_p_boost, gam_p_boost = boost_worldline(sol_S["t"], sol_S["r"], sol_S["v"], beta_vec, c=c)

    E_p, B_p = boost_em_fields(E_vec, B_vec, beta_vec, c=c)
    x0_4 = np.array([0.0, r0[0], r0[1], r0[2]], dtype=np.float64)
    x0_4p = lorentz_boost_matrix(beta_vec) @ x0_4
    r0_p = x0_4p[1:]
    v0_p = boost_velocity(v0, beta_vec, c=c)

    sol_Sp = integrate_em_scipy(
        r0_p,
        v0_p,
        E_p,
        B_p,
        t_span=(float(t_p[0]), float(t_p[-1])),
        t_eval=t_p,
        q=q,
        m=m,
        c=c,
    )

    I1_S, I2_S = field_invariants(E_vec, B_vec, c=c)
    I1_Sp, I2_Sp = field_invariants(E_p, B_p, c=c)

    return {
        "sol_S": sol_S,
        "sol_Sp": sol_Sp,
        "t_p": t_p,
        "r_p_boost": r_p_boost,
        "v_p_boost": v_p_boost,
        "gam_p_boost": gam_p_boost,
        "E_p": E_p,
        "B_p": B_p,
        "max_pos_diff": float(np.max(np.linalg.norm(r_p_boost - sol_Sp["r"], axis=1))),
        "max_tau_diff": float(np.max(np.abs(sol_S["tau"] - sol_Sp["tau"]))),
        "I1_S": I1_S,
        "I2_S": I2_S,
        "I1_Sp": I1_Sp,
        "I2_Sp": I2_Sp,
    }


def main() -> None:
    # Baseline demo: pure B field in S, boosted transversely along +x to observer S'
    E_S = np.array([0.0, 0.0, 0.0])
    B_S = np.array([0.0, 0.0, 1.0])
    r0 = np.array([0.0, 0.0, 0.0])
    v0 = np.array([0.0, 0.5, 0.2])
    beta = np.array([0.4, 0.0, 0.0])

    cmp = compare_in_observer_frame(r0, v0, E_S, B_S, beta, t_max=20.0, n_eval=1200)
    print("=== Relativistic Covariance Demo: Pure B in S -> Boosted Observer S' (beta = (0.4, 0, 0)) ===")
    print(f"  Fields in S  : E = {E_S}, B = {B_S}")
    print(f"  Fields in S' : E' = {np.round(cmp['E_p'], 5)}, B' = {np.round(cmp['B_p'], 5)}")
    print(f"  Invariants   : I1 = {cmp['I1_S']:.6f} -> {cmp['I1_Sp']:.6f} | I2 = {cmp['I2_S']:.6f} -> {cmp['I2_Sp']:.6f}")
    print(f"  Max |r'_boosted - r'_direct_S'| : {cmp['max_pos_diff']:.3e}")
    print(f"  Max |tau_S - tau_S'|            : {cmp['max_tau_diff']:.3e}")

    sol_S, sol_Sp = cmp["sol_S"], cmp["sol_Sp"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)

    axes[0].plot(sol_S["r"][:, 0], sol_S["r"][:, 1], color="#3333b2", lw=2.2)
    axes[0].set_aspect("equal", adjustable="box")
    axes[0].set_xlabel(r"$x$ (lab $S$)")
    axes[0].set_ylabel(r"$y$ (lab $S$)")
    axes[0].set_title(r"Lab $S$: Pure $\mathbf{B}=(0,0,1)$ circle")
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(cmp["r_p_boost"][:, 0], cmp["r_p_boost"][:, 1], color="#3333b2", lw=2.4, label="Solve in $S$, then boost")
    axes[1].plot(sol_Sp["r"][:, 0], sol_Sp["r"][:, 1], color="#bc2c65", lw=1.7, ls="--", label="Boost fields, solve in $S'$")
    axes[1].set_xlabel(r"$x'$ (observer $S'$)")
    axes[1].set_ylabel(r"$y'$ (observer $S'$)")
    axes[1].set_title(rf"Observer $S'$ ($\beta_x=0.4$): diff $= {cmp['max_pos_diff']:.1e}$")
    axes[1].legend(fontsize=8.5)
    axes[1].grid(True, alpha=0.3)

    axes[2].plot(sol_S["tau"], sol_S["t"], color="#3333b2", lw=2.2, label=r"Lab time $t(\tau)$")
    axes[2].plot(sol_Sp["tau"], sol_Sp["t"], color="#008000", lw=2.2, ls="--", label=r"Observer time $t'(\tau)$")
    axes[2].plot(sol_S["tau"], sol_S["tau"], color="#666666", lw=1.3, ls=":", label=r"Proper time $\tau$")
    axes[2].set_xlabel(r"Invariant proper time $\tau$")
    axes[2].set_ylabel(r"Coordinate time $t,\,t'$")
    axes[2].set_title("Time dilation across frames")
    axes[2].legend(fontsize=8.8)
    axes[2].grid(True, alpha=0.3)

    out_path = "relativistic_em_observers.png"
    fig.savefig(out_path, dpi=160, facecolor="white")
    print(f"[Lab 004] Saved summary figure to {out_path}")
    if "--no-show" not in sys.argv and os.environ.get("DISPLAY"):
        plt.show()


if __name__ == "__main__":
    main()
