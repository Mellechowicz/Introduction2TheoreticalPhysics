"""
Laboratory Class 001 — Bridging SymPy and Matplotlib: Phase Portraits & Bifurcations
====================================================================================
Connects symbolic derivations in SymPy with scientific visualization in Matplotlib
via `sympy.lambdify`.

Physical Problems Covered:
1. Simple Pendulum Phase Portrait (Lecture 001 Ex. 1 & Lecture 003 Slide 11):
   - Libration (closed orbits, E < m*g*l),
   - Separatrix (E = m*g*l),
   - Rotation (open orbits, E > m*g*l),
   - Liouville's theorem check: div(theta_dot, p_dot) = 0.
2. Bead on a Rotating Hoop (Lecture 001 Ex. 2, Slides 16-17):
   - Symbolic derivation of L from 3D Cartesian coordinates on a rotating hoop,
   - Effective potential V_eff(theta) and equilibrium analysis,
   - Supercritical pitchfork bifurcation at omega_c = sqrt(g / R).
"""

import sys
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt


def analyze_and_plot_pendulum(save_path: str = "pendulum_phase_portrait.png") -> None:
    """
    Symbolically derives the simple pendulum Hamiltonian and phase-space velocity
    field, checks Liouville's theorem, and plots the phase portrait using Matplotlib.
    """
    # --- 1. Symbolic Derivation in SymPy ---
    theta, p_theta = sp.symbols("theta p_theta", real=True)
    m, l, g = sp.symbols("m l g", positive=True, real=True)

    # Hamiltonian from Lecture 003, Slide 11:
    # H = p_theta^2 / (2 m l^2) - m g l cos(theta)
    H_sym = p_theta**2 / (2 * m * l**2) - m * g * l * sp.cos(theta)

    # Hamilton's canonical equations:
    theta_dot_sym = sp.diff(H_sym, p_theta)
    p_dot_sym = -sp.diff(H_sym, theta)

    # Liouville's theorem (Lecture 003, Slide 15): divergence of phase-space flow
    div_flow = sp.simplify(sp.diff(theta_dot_sym, theta) + sp.diff(p_dot_sym, p_theta))
    print("[Pendulum] Hamiltonian H(theta, p_theta) =", H_sym)
    print("[Pendulum] Phase-space divergence (Liouville's theorem): div(z_dot) =", div_flow)

    # Substitute dimensionless units m=1, l=1, g=1 (so E_separatrix = m*g*l = 1)
    params = {m: 1.0, l: 1.0, g: 1.0}
    H_num = sp.lambdify((theta, p_theta), H_sym.subs(params), modules="numpy")
    theta_dot_num = sp.lambdify((theta, p_theta), theta_dot_sym.subs(params), modules="numpy")
    p_dot_num = sp.lambdify((theta, p_theta), p_dot_sym.subs(params), modules="numpy")

    # --- 2. Numerical Evaluation on a Phase-Space Grid ---
    theta_vals = np.linspace(-2.2 * np.pi, 2.2 * np.pi, 400)
    p_vals = np.linspace(-3.2, 3.2, 300)
    TH, P = np.meshgrid(theta_vals, p_vals)

    E_grid = H_num(TH, P)
    dTH = theta_dot_num(TH, P)
    dP = np.broadcast_to(p_dot_num(TH, P), TH.shape)

    # --- 3. Matplotlib Visualization ---
    fig, ax = plt.subplots(figsize=(10, 5.5), constrained_layout=True)

    # Filled energy contours
    cf = ax.contourf(TH, P, E_grid, levels=30, cmap="viridis", alpha=0.85)
    cbar = fig.colorbar(cf, ax=ax, label=r"Dimensionless Energy $E / (mg\ell)$")

    # Phase-space streamlines (Hamiltonian vector field)
    ax.streamplot(
        theta_vals,
        p_vals,
        dTH,
        dP,
        color="white",
        linewidth=0.8,
        density=1.4,
        arrowsize=0.9,
    )

    # Highlight the separatrix E = +m*g*l = +1.0 (Lecture 003, Slide 11)
    ax.contour(
        TH,
        P,
        E_grid,
        levels=[1.0],
        colors="crimson",
        linewidths=2.5,
        linestyles="--",
    )
    ax.plot([], [], color="crimson", lw=2.5, ls="--", label=r"Separatrix ($E = +mg\ell$)")

    # Mark stable centers (theta = 2n*pi) and unstable saddles (theta = (2n+1)*pi)
    stable_thetas = [-2 * np.pi, 0.0, 2 * np.pi]
    unstable_thetas = [-np.pi, np.pi]
    ax.scatter(
        stable_thetas,
        np.zeros_like(stable_thetas),
        color="lime",
        edgecolors="black",
        s=80,
        zorder=5,
        label=r"Stable equilibria ($E = -mg\ell$)",
    )
    ax.scatter(
        unstable_thetas,
        np.zeros_like(unstable_thetas),
        color="red",
        edgecolors="black",
        marker="D",
        s=75,
        zorder=5,
        label=r"Unstable saddle points ($E = +mg\ell$)",
    )

    ax.set_xticks(
        [-2 * np.pi, -np.pi, 0, np.pi, 2 * np.pi],
        [r"$-2\pi$", r"$-\pi$", r"$0$", r"$\pi$", r"$2\pi$"],
    )
    ax.set_xlabel(r"Angle $\theta$ [rad]", fontsize=12)
    ax.set_ylabel(r"Canonical Momentum $p_\theta / (m\ell^2\sqrt{g/\ell})$", fontsize=12)
    ax.set_title(
        r"Simple Pendulum Phase Portrait: $H(\theta, p_\theta) = \frac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta$",
        fontsize=13,
    )
    ax.legend(loc="upper right", framealpha=0.95)
    fig.savefig(save_path, dpi=160)
    print(f"[Pendulum] Saved phase portrait to {save_path}")


def analyze_and_plot_rotating_hoop(save_path: str = "rotating_hoop_bifurcation.png") -> None:
    """
    Symbolically derives the Lagrangian and effective potential of a bead on a
    rotating circular hoop (Lecture 001, Example 2, Slides 16-17) and plots the
    effective potential and pitchfork bifurcation diagram.
    """
    # --- 1. Symbolic Derivation from 3D Rotating Cartesian Coordinates ---
    t = sp.symbols("t", real=True)
    m, R, g, omega = sp.symbols("m R g omega", positive=True, real=True)
    theta_t = sp.Function("theta")(t)

    # Hoop of radius R rotating around the vertical z-axis with angular velocity omega:
    x = R * sp.sin(theta_t) * sp.cos(omega * t)
    y = R * sp.sin(theta_t) * sp.sin(omega * t)
    z = -R * sp.cos(theta_t)

    vx, vy, vz = sp.diff(x, t), sp.diff(y, t), sp.diff(z, t)
    T = sp.simplify(sp.Rational(1, 2) * m * (vx**2 + vy**2 + vz**2))
    V = m * g * z
    L = sp.simplify(T - V)

    # Euler-Lagrange equation
    theta_dot = sp.diff(theta_t, t)
    eom = sp.simplify(sp.diff(sp.diff(L, theta_dot), t) - sp.diff(L, theta_t))

    # Effective potential V_eff(theta) such that L = 1/2 m R^2 theta_dot^2 - V_eff(theta)
    theta = sp.symbols("theta", real=True)
    gamma = sp.symbols("gamma", positive=True, real=True)  # gamma = (omega / omega_c)^2 = omega^2 R / g
    # Dimensionless effective potential v_eff(theta) = V_eff / (m g R)
    v_eff_sym = -sp.cos(theta) - sp.Rational(1, 2) * gamma * sp.sin(theta) ** 2
    dv_dtheta = sp.simplify(sp.diff(v_eff_sym, theta))
    d2v_dtheta2 = sp.simplify(sp.diff(dv_dtheta, theta))

    # Solve for non-trivial equilibrium cos(theta*)
    cos_theta_star = sp.solve(sp.Eq(1 - gamma * sp.cos(theta), 0), sp.cos(theta))[0]

    print("\n[Rotating Hoop] Derived 3D->1D Lagrangian L(theta, theta_dot):")
    sp.pprint(L)
    print("[Rotating Hoop] Euler-Lagrange Equation (= 0):")
    sp.pprint(sp.simplify(eom / (m * R**2)))
    print(f"[Rotating Hoop] Dimensionless dV_eff/dtheta = {dv_dtheta}")
    print(f"[Rotating Hoop] Non-trivial equilibria for omega > sqrt(g/R): cos(theta*) = {cos_theta_star} = g / (omega^2 R)")

    # --- 2. Numerical Evaluation via lambdify ---
    v_eff_fn = sp.lambdify((theta, gamma), v_eff_sym, modules="numpy")
    d2v_fn = sp.lambdify((theta, gamma), d2v_dtheta2, modules="numpy")

    theta_grid = np.linspace(-np.pi, np.pi, 500)
    omega_ratios = [0.7, 1.0, 1.5]  # omega / omega_c

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)

    # Panel 1: Effective potential V_eff(theta) for subcritical, critical, supercritical omega
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    for ratio, col in zip(omega_ratios, colors):
        gam_val = ratio**2
        v_curve = v_eff_fn(theta_grid, gam_val)
        ax1.plot(
            theta_grid,
            v_curve,
            color=col,
            lw=2.3,
            label=rf"$\omega / \omega_c = {ratio:.1f}$ ($\gamma = {gam_val:.2f}$)",
        )
        # Mark stable minima
        if ratio <= 1.0:
            ax1.scatter([0.0], [v_eff_fn(0.0, gam_val)], color=col, s=70, zorder=5)
        else:
            th_eq = np.arccos(1.0 / gam_val)
            ax1.scatter(
                [-th_eq, th_eq],
                [v_eff_fn(-th_eq, gam_val), v_eff_fn(th_eq, gam_val)],
                color=col,
                s=70,
                zorder=5,
            )
            ax1.scatter(
                [0.0],
                [v_eff_fn(0.0, gam_val)],
                facecolors="white",
                edgecolors=col,
                s=70,
                lw=2,
                zorder=5,
            )

    ax1.set_xticks(
        [-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi],
        [r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"],
    )
    ax1.set_xlabel(r"Angle $\theta$ [rad]", fontsize=11)
    ax1.set_ylabel(r"Effective Potential $V_{\mathrm{eff}}(\theta) / (mgR)$", fontsize=11)
    ax1.set_title(r"Bead on a Rotating Hoop: Effective Potential", fontsize=12)
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper center")

    # Panel 2: Supercritical Pitchfork Bifurcation Diagram theta*(omega / omega_c)
    r_sub = np.linspace(0.0, 1.0, 100)
    r_sup = np.linspace(1.0, 2.5, 250)
    th_branch = np.arccos(1.0 / (r_sup**2))

    ax2.plot(r_sub, np.zeros_like(r_sub), color="#1f77b4", lw=2.5, label=r"Stable equilibrium ($d^2V_{\mathrm{eff}}/d\theta^2 > 0$)")
    ax2.plot(r_sup, np.zeros_like(r_sup), color="crimson", lw=2.0, ls="--", label=r"Unstable equilibrium ($d^2V_{\mathrm{eff}}/d\theta^2 < 0$)")
    ax2.plot(r_sup, th_branch, color="#1f77b4", lw=2.5)
    ax2.plot(r_sup, -th_branch, color="#1f77b4", lw=2.5)
    ax2.axvline(1.0, color="gray", ls=":", lw=1.2, label=r"Critical speed $\omega_c = \sqrt{g/R}$")

    ax2.set_yticks(
        [-np.pi / 2, -np.pi / 4, 0, np.pi / 4, np.pi / 2],
        [r"$-\pi/2$", r"$-\pi/4$", r"$0$", r"$\pi/4$", r"$\pi/2$"],
    )
    ax2.set_xlabel(r"Dimensionless Rotation Speed $\omega / \omega_c$", fontsize=11)
    ax2.set_ylabel(r"Equilibrium Angle $\theta^*$ [rad]", fontsize=11)
    ax2.set_title(r"Pitchfork Bifurcation: $\cos\theta^* = (\omega_c / \omega)^2$", fontsize=12)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper left")

    fig.savefig(save_path, dpi=160)
    print(f"[Rotating Hoop] Saved bifurcation analysis to {save_path}")


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    analyze_and_plot_pendulum()
    analyze_and_plot_rotating_hoop()
    if "--no-show" not in sys.argv:
        plt.show()
