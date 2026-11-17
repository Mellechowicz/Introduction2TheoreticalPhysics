"""
Laboratory Class 003 — Part A: Single Particle with Imposed Spatial Constraints
===============================================================================
Covers Syllabus Laboratory Topic 1:
  "solving equation of motion of single particle with imposed spatial constrictions"

Physical Problems from Lectures:
1. Particle Sliding off a Frictionless Sphere (Lecture 002 Slide 18 & Lecture 003 Slides 5-6):
   - Symbolic derivation with Lagrange multiplier lambda(t) for constraint f(r) = r - R = 0,
   - Numerical integration with `scipy.integrate.solve_ivp` using a terminal event
     to detect the exact detachment point where normal force N = lambda = 0,
   - Continuation into 2D parabolic free flight after detachment.
2. Swinging Atwood Machine (Lecture 004 Slide 12):
   - Holonomic string constraint r + y_M = l reducing 3 Cartesian coordinates to 2 DOF (r, theta),
   - Symbolic derivation of coupled EOMs in SymPy,
   - Comparing the integrable mass ratio M/m = 3 (Tufillaro 1986) against chaotic orbits.
"""

import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


def simulate_particle_on_sphere() -> dict:
    """
    Derives the constrained equations of motion and normal force lambda for a
    particle of mass m on a sphere of radius R (Lecture 002 Slide 18 & Lecture 003 Slide 5),
    then integrates the motion with solve_ivp event detection until detachment
    and follows the subsequent parabolic free fall.
    """
    # --- 1. Symbolic Derivation with Lagrange Multiplier in SymPy ---
    t = sp.symbols("t", real=True)
    m, R, g, lam = sp.symbols("m R g lambda", positive=True, real=True)
    r = sp.Function("r")(t)
    theta = sp.Function("theta")(t)

    r_dot, theta_dot = sp.diff(r, t), sp.diff(theta, t)
    r_ddot, theta_ddot = sp.diff(r_dot, t), sp.diff(theta_dot, t)

    # Free polar Lagrangian and constraint f(r) = r - R = 0
    L = sp.Rational(1, 2) * m * (r_dot**2 + r**2 * theta_dot**2) - m * g * r * sp.cos(theta)
    f_constr = r - R

    # Extended Euler-Lagrange equations: d/dt(dL/dq_dot) - dL/dq = lambda * df/dq
    el_r = sp.simplify(sp.diff(sp.diff(L, r_dot), t) - sp.diff(L, r) - lam * sp.diff(f_constr, r))
    el_theta = sp.simplify(sp.diff(sp.diff(L, theta_dot), t) - sp.diff(L, theta) - lam * sp.diff(f_constr, theta))

    # Impose constraint r = R, r_dot = 0, r_ddot = 0
    on_sphere = {r_ddot: 0, r_dot: 0, r: R}
    lam_expr = sp.solve(sp.Eq(el_r.subs(on_sphere), 0), lam)[0]
    theta_ddot_expr = sp.solve(sp.Eq(el_theta.subs(on_sphere), 0), theta_ddot)[0]

    print("=== 1. Particle Sliding off a Sphere (Lecture 002 Slide 18 & Lecture 003 Slide 5) ===")
    print("  Normal force N = lambda(theta, theta_dot) =", lam_expr)
    print("  Angular acceleration theta_ddot           =", theta_ddot_expr)

    # --- 2. Numerical Integration with Detachment Event Detection ---
    R_val, g_val, m_val = 1.0, 9.81, 1.0
    # Start near top of sphere with tiny perturbation theta(0) = 1e-3 rad, theta_dot(0) = 0
    y0 = [1e-3, 0.0]

    def sphere_rhs(t_val: float, y: np.ndarray) -> list[float]:
        th, dth = y
        return [dth, (g_val / R_val) * np.sin(th)]

    def detachment_event(t_val: float, y: np.ndarray) -> float:
        th, dth = y
        # Normal force N / m = g * cos(theta) - R * theta_dot^2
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
    th_exact = np.arccos(2.0 / 3.0)

    print(f"  Numerical detachment angle : theta* = {np.degrees(th_detach):.4f} deg (cos(theta*) = {np.cos(th_detach):.6f})")
    print(f"  Analytical lecture result  : theta* = {np.degrees(th_exact):.4f} deg (cos(theta*) = 2/3 = {2/3:.6f})")

    # Sample constrained trajectory
    t_c = np.linspace(0.0, t_detach, 300)
    th_c, dth_c = sol_constrained.sol(t_c)
    x_c = R_val * np.sin(th_c)
    y_c = R_val * np.cos(th_c)
    N_c = m_val * (g_val * np.cos(th_c) - R_val * dth_c**2)

    # Free flight after detachment until hitting floor y = -R
    x_det = R_val * np.sin(th_detach)
    y_det = R_val * np.cos(th_detach)
    vx_det = R_val * dth_detach * np.cos(th_detach)
    vy_det = -R_val * dth_detach * np.sin(th_detach)

    # Solve y_det + vy_det * tau - 0.5 * g * tau^2 = -R_val
    tau_hit = (vy_det + np.sqrt(vy_det**2 + 2.0 * g_val * (y_det + R_val))) / g_val
    tau_free = np.linspace(0.0, tau_hit, 150)
    x_free = x_det + vx_det * tau_free
    y_free = y_det + vy_det * tau_free - 0.5 * g_val * tau_free**2

    return {
        "R": R_val,
        "m": m_val,
        "g": g_val,
        "th_c": th_c,
        "N_c": N_c,
        "x_c": x_c,
        "y_c": y_c,
        "x_free": x_free,
        "y_free": y_free,
        "x_det": x_det,
        "y_det": y_det,
        "th_detach": th_detach,
    }



if __name__ == "__main__":
    res = simulate_particle_on_sphere()
    print("Detached at x =", res["x_det"], "y =", res["y_det"])
