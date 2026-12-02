"""
Laboratory Class 003 — Part A: Single Particle with Imposed Spatial Constraints
===============================================================================
Covers Syllabus Laboratory Topic 1:
  "solving equation of motion of single particle with imposed spatial constrictions"

Physical Systems from Lectures:
1. Particle sliding off a fixed frictionless sphere of radius R under gravity
   (Lecture 002, Slide 18 & Lecture 003, Slides 5-6):
   - Uses SymPy and a Lagrange multiplier `lambda` for the holonomic constraint f(r) = r - R = 0
     to derive both the equation of motion and the normal reaction force N(theta, theta_dot).
   - Uses `scipy.integrate.solve_ivp` with terminal event detection (`N = 0`) to detect the
     exact detachment point and transition smoothly to parabolic free flight!
2. Swinging Atwood Machine in polar coordinates (r, theta) (Lecture 004, Slide 12):
   - Contrasts the integrable mass ratio M/m = 3 with a chaotic trajectory M/m = 1.65.
"""

import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


def simulate_particle_on_sphere(v0: float = 0.0, verbose: bool = True) -> dict:
    """
    Derives (when verbose=True) and numerically simulates a particle of mass m
    starting at the top of a frictionless sphere of radius R with initial
    horizontal speed `v0 = R * theta_dot(0) >= 0`.

    Returns a dictionary containing constrained & free-fall trajectories,
    detachment angle `th_detach` [rad], and horizontal floor landing coordinate `x_hit`.
    """
    R_val, g_val, m_val = 1.0, 9.81, 1.0

    if verbose:
        t = sp.symbols("t", real=True)
        m, g, R = sp.symbols("m g R", positive=True, real=True)
        lam = sp.Function("lambda")(t)
        r = sp.Function("r")(t)
        theta = sp.Function("theta")(t)

        r_dot, theta_dot = sp.diff(r, t), sp.diff(theta, t)
        r_ddot, theta_ddot = sp.diff(r_dot, t), sp.diff(theta_dot, t)

        # Free polar Lagrangian and holonomic constraint f(r) = r - R = 0
        L = sp.Rational(1, 2) * m * (r_dot**2 + r**2 * theta_dot**2) - m * g * r * sp.cos(theta)
        f_constr = r - R

        # Extended Euler-Lagrange equations: d/dt(dL/dq_dot) - dL/dq = lambda * df/dq
        el_r = sp.simplify(sp.diff(sp.diff(L, r_dot), t) - sp.diff(L, r) - lam * sp.diff(f_constr, r))
        el_theta = sp.simplify(sp.diff(sp.diff(L, theta_dot), t) - sp.diff(L, theta) - lam * sp.diff(f_constr, theta))

        on_sphere = {r_ddot: 0, r_dot: 0, r: R}
        lam_expr = sp.solve(sp.Eq(el_r.subs(on_sphere), 0), lam)[0]
        theta_ddot_expr = sp.solve(sp.Eq(el_theta.subs(on_sphere), 0), theta_ddot)[0]

        print("=== 1. Particle Sliding off a Sphere (Lecture 002 Slide 18 & Lecture 003 Slide 5) ===")
        print("  Normal force N = lambda(theta, theta_dot) =", lam_expr)
        print("  Angular acceleration theta_ddot           =", theta_ddot_expr)

    # Critical top speed v_crit = sqrt(g * R): if v0 >= v_crit, N(0) <= 0 immediately!
    if v0**2 >= g_val * R_val:
        th_detach = 0.0
        dth_detach = v0 / R_val
        th_c = np.array([0.0])
        x_c, y_c = np.array([0.0]), np.array([R_val])
        N_c = np.array([0.0])
    else:
        # Start near top of sphere; when v0 == 0 we use tiny angle 1e-3 rad to break unstable equilibrium
        th0 = 1e-3 if v0 == 0.0 else 1e-6
        y0 = [th0, v0 / R_val]

        def sphere_rhs(t_val: float, y: np.ndarray) -> list[float]:
            th, dth = y
            return [dth, (g_val / R_val) * np.sin(th)]

        def detachment_event(t_val: float, y: np.ndarray) -> float:
            th, dth = y
            # Normal reaction N / m = g * cos(theta) - R * theta_dot^2
            return g_val * np.cos(th) - R_val * dth**2

        detachment_event.terminal = True
        detachment_event.direction = -1.0

        sol_constrained = solve_ivp(
            sphere_rhs,
            t_span=(0.0, 5.0),
            y0=y0,
            method="DOP853",
            events=detachment_event,
            dense_output=True,
            rtol=1e-11,
            atol=1e-13,
        )

        t_detach = float(sol_constrained.t_events[0][0])
        th_detach, dth_detach = sol_constrained.y_events[0][0]

        t_c = np.linspace(0.0, t_detach, 300)
        th_c, dth_c = sol_constrained.sol(t_c)
        x_c = R_val * np.sin(th_c)
        y_c = R_val * np.cos(th_c)
        N_c = m_val * (g_val * np.cos(th_c) - R_val * dth_c**2)

    if verbose:
        cos_exact = min(1.0, (2.0 + v0**2 / (g_val * R_val)) / 3.0)
        th_exact = np.arccos(cos_exact)
        print(f"  Initial horizontal speed   : v0 = {v0:.4f} m/s")
        print(f"  Numerical detachment angle : theta* = {np.degrees(th_detach):.4f} deg (cos(theta*) = {np.cos(th_detach):.6f})")
        print(f"  Analytical result          : theta* = {np.degrees(th_exact):.4f} deg (cos(theta*) = {cos_exact:.6f})")

    # Free parabolic flight after detachment until hitting floor y = -R
    x_det = R_val * np.sin(th_detach)
    y_det = R_val * np.cos(th_detach)
    vx_det = R_val * dth_detach * np.cos(th_detach)
    vy_det = -R_val * dth_detach * np.sin(th_detach)

    # Solve y_det + vy_det * tau - 0.5 * g * tau^2 = -R_val for positive flight time tau_hit
    tau_hit = (vy_det + np.sqrt(vy_det**2 + 2.0 * g_val * (y_det + R_val))) / g_val
    tau_free = np.linspace(0.0, tau_hit, 150)
    x_free = x_det + vx_det * tau_free
    y_free = y_det + vy_det * tau_free - 0.5 * g_val * tau_free**2

    return {
        "R": R_val,
        "m": m_val,
        "g": g_val,
        "v0": v0,
        "th_c": th_c,
        "N_c": N_c,
        "x_c": x_c,
        "y_c": y_c,
        "x_free": x_free,
        "y_free": y_free,
        "x_det": x_det,
        "y_det": y_det,
        "th_detach": float(th_detach),
        "x_hit": float(x_free[-1]),
    }


def simulate_swinging_atwood() -> dict:
    """
    Symbolically derives the EOMs for the Swinging Atwood Machine (Lecture 004, Slide 12)
    and integrates both the integrable case (M/m = 3) and a non-integrable case (M/m = 1.65).
    """
    t = sp.symbols("t", real=True)
    m, M, g = sp.symbols("m M g", positive=True, real=True)
    r = sp.Function("r")(t)
    theta = sp.Function("theta")(t)
    r_dot, theta_dot = sp.diff(r, t), sp.diff(theta, t)
    r_ddot, theta_ddot = sp.diff(r_dot, t), sp.diff(theta_dot, t)

    L = (
        sp.Rational(1, 2) * (M + m) * r_dot**2
        + sp.Rational(1, 2) * m * r**2 * theta_dot**2
        + m * g * r * sp.cos(theta)
        - M * g * r
    )

    el_r = sp.simplify(sp.diff(sp.diff(L, r_dot), t) - sp.diff(L, r))
    el_theta = sp.simplify(sp.diff(sp.diff(L, theta_dot), t) - sp.diff(L, theta))
    sol_acc = sp.solve([sp.Eq(el_r, 0), sp.Eq(el_theta, 0)], (r_ddot, theta_ddot))

    print("\n=== 2. Swinging Atwood Machine (Lecture 004, Slide 12) ===")
    print("  r_ddot     =", sp.simplify(sol_acc[r_ddot]))
    print("  theta_ddot =", sp.simplify(sol_acc[theta_ddot]))

    r_sym, th_sym, dr_sym, dth_sym = sp.symbols("r_s th_s dr_s dth_s", real=True)
    subs_vars = {r: r_sym, theta: th_sym, r_dot: dr_sym, theta_dot: dth_sym}
    r_ddot_fn = sp.lambdify(
        (r_sym, th_sym, dr_sym, dth_sym, m, M, g),
        sol_acc[r_ddot].subs(subs_vars),
        modules="numpy",
    )
    th_ddot_fn = sp.lambdify(
        (r_sym, th_sym, dr_sym, dth_sym, m, M, g),
        sol_acc[theta_ddot].subs(subs_vars),
        modules="numpy",
    )

    results = {}
    for label, M_ratio, th0, t_max in [
        ("Integrable (M/m = 3.0)", 3.0, np.pi / 2.2, 22.0),
        ("Chaotic (M/m = 1.65)", 1.65, np.pi / 2.8, 28.0),
    ]:
        m_val, M_val, g_val = 1.0, M_ratio, 1.0

        def rhs(t_val: float, y: np.ndarray) -> list[float]:
            rv, thv, drv, dthv = y
            return [
                drv,
                dthv,
                float(r_ddot_fn(rv, thv, drv, dthv, m_val, M_val, g_val)),
                float(th_ddot_fn(rv, thv, drv, dthv, m_val, M_val, g_val)),
            ]

        y0 = [1.0, th0, 0.0, 0.0]
        t_eval = np.linspace(0.0, t_max, 3000)
        sol = solve_ivp(rhs, (0.0, t_max), y0, t_eval=t_eval, method="DOP853", rtol=1e-10, atol=1e-12)
        rv, thv = sol.y[0], sol.y[1]
        results[label] = {
            "x": rv * np.sin(thv),
            "y": -rv * np.cos(thv),
        }

    return results


def plot_constrained_systems(save_path: str = "constrained_single_particle.png") -> None:
    sphere_data = simulate_particle_on_sphere(v0=0.0, verbose=True)
    atwood_data = simulate_swinging_atwood()

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

    R = sphere_data["R"]
    phi_circle = np.linspace(0.0, np.pi, 200)
    axes[0].fill_between(R * np.sin(phi_circle), -R, R * np.cos(phi_circle), color="#e0e6ed", alpha=0.7, label="Fixed Sphere ($r = R$)")
    axes[0].plot(R * np.sin(phi_circle), R * np.cos(phi_circle), "k-", lw=1.5)
    axes[0].plot(sphere_data["x_c"], sphere_data["y_c"], color="#1f77b4", lw=2.5, label=r"Constrained slide ($N > 0$)")
    axes[0].plot(sphere_data["x_free"], sphere_data["y_free"], color="crimson", lw=2.2, ls="--", label=r"Parabolic free fall ($N = 0$)")
    axes[0].scatter(
        [sphere_data["x_det"]],
        [sphere_data["y_det"]],
        color="red",
        edgecolors="black",
        s=85,
        zorder=5,
        label=rf"Detachment $\theta^* = {np.degrees(sphere_data['th_detach']):.2f}^\circ$",
    )
    axes[0].set_aspect("equal", adjustable="box")
    axes[0].set_xlim(0.0, 1.8 * R)
    axes[0].set_ylim(-R, 1.15 * R)
    axes[0].set_xlabel(r"$x / R$", fontsize=11)
    axes[0].set_ylabel(r"$y / R$", fontsize=11)
    axes[0].set_title(r"Particle on a Sphere ($\cos\theta^* = 2/3$, Lec. 002/003)", fontsize=11.5)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right", fontsize=8.5)

    th_deg = np.degrees(sphere_data["th_c"])
    N_norm = sphere_data["N_c"] / (sphere_data["m"] * sphere_data["g"])
    axes[1].plot(th_deg, N_norm, color="#1f77b4", lw=2.5, label=r"Numerical $N(\theta)/(mg)$")
    axes[1].plot(
        th_deg,
        3.0 * np.cos(sphere_data["th_c"]) - 2.0,
        "k:",
        lw=2.0,
        label=r"Analytical $3\cos\theta - 2$",
    )
    axes[1].axhline(0.0, color="crimson", ls="--", lw=1.2)
    axes[1].axvline(np.degrees(np.arccos(2.0 / 3.0)), color="crimson", ls="--", lw=1.2, label=r"$\theta^* = \arccos(2/3) \approx 48.19^\circ$")
    axes[1].set_xlabel(r"Angle $\theta$ [deg]", fontsize=11)
    axes[1].set_ylabel(r"Normal Force $\lambda / (mg)$", fontsize=11)
    axes[1].set_title(r"Lagrange Multiplier $\lambda(\theta) = mg(3\cos\theta - 2)$", fontsize=11.5)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right", fontsize=9)

    colors = ["#1f77b4", "#ff7f0e"]
    for (label, orbit), col in zip(atwood_data.items(), colors):
        axes[2].plot(orbit["x"], orbit["y"], color=col, lw=1.3, alpha=0.85, label=label)
    axes[2].scatter([0.0], [0.0], color="black", marker="^", s=70, zorder=5, label="Pulley (0, 0)")
    axes[2].set_aspect("equal", adjustable="box")
    axes[2].set_xlabel(r"$x = r\sin\theta$", fontsize=11)
    axes[2].set_ylabel(r"$y = -r\cos\theta$", fontsize=11)
    axes[2].set_title("Swinging Atwood Machine Orbits (Lecture 004, Slide 12)", fontsize=11.5)
    axes[2].grid(True, alpha=0.3)
    axes[2].legend(loc="lower left", fontsize=8.5)

    fig.savefig(save_path, dpi=160)
    print(f"\n[Constrained Particle] Saved figure to {save_path}")


if __name__ == "__main__":
    plot_constrained_systems()
    if "--no-show" not in sys.argv:
        plt.show()
