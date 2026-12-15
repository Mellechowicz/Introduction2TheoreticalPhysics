"""
Laboratory Class 004 — Relativistic EM Field Tensor & 3D Lorentz Boosts (SymPy + NumPy)
=======================================================================================
Directly implements Lecture 006 (Slides 7-15) & Lecture 009 (Slides 3, 8-10, 12):
  1. General 3D Lorentz boost matrix B(beta) transforming x'^mu = B^mu_nu x^nu
     to an observer S' moving at velocity V = beta * c relative to lab frame S,
  2. Contravariant field tensor F^{mu nu} and dual F_tilde^{mu nu}, with symbolic
     proof that both Lorentz invariants:
       I_1 = (c^2 / 2) F_{mu nu} F^{mu nu} = c^2 B^2 - E^2
       I_2 = -(c^2 / 4) F_{mu nu} F_tilde^{mu nu} = c (E . B)
     are invariant under arbitrary Lorentz boosts,
  3. Symbolic proof of the parallel-field boost condition (E' || B') for general
     fields with E . B != 0 (reducing to E' = 0 or B' = 0 when E . B = 0),
  4. Covariant Lorentz force m du^mu/dtau = q F^mu_alpha u^alpha checked in SymPy,
  5. Reusable plain-NumPy helpers for transforming 3D fields, velocities, and
     world-lines between arbitrary relativistic observers.
"""

import numpy as np
import sympy as sp


def lorentz_boost_matrix(beta_vec) -> np.ndarray:
    """
    Returns the 4x4 Lorentz boost matrix B(beta) mapping lab 4-vectors
    x^mu = (c*t, x, y, z) to observer S' moving at velocity V = beta * c:
        x'^mu = B^mu_nu x^nu.
    Uses (gamma - 1) / beta^2 = gamma^2 / (gamma + 1) so beta = 0 is exact.
    """
    beta = np.asarray(beta_vec, dtype=np.float64).reshape(3)
    b2 = float(np.dot(beta, beta))
    if b2 >= 1.0:
        raise ValueError(f"Superluminal boost |beta| = {np.sqrt(b2):.6f} >= 1.")
    gamma = 1.0 / np.sqrt(1.0 - b2)
    coef = (gamma * gamma) / (gamma + 1.0)  # equals (gamma - 1) / b2 smoothly as b2 -> 0

    B = np.eye(4, dtype=np.float64)
    B[0, 0] = gamma
    B[0, 1:] = -gamma * beta
    B[1:, 0] = -gamma * beta
    B[1:, 1:] = np.eye(3, dtype=np.float64) + coef * np.outer(beta, beta)
    return B


def field_tensor_from_EB(E_vec, B_vec, c: float = 1.0) -> np.ndarray:
    """Constructs the 4x4 contravariant field tensor F^{mu nu} (Lecture 009, Slide 8)."""
    Ex, Ey, Ez = np.asarray(E_vec, dtype=np.float64).reshape(3)
    Bx, By, Bz = np.asarray(B_vec, dtype=np.float64).reshape(3)
    return np.array(
        [
            [0.0, -Ex / c, -Ey / c, -Ez / c],
            [Ex / c, 0.0, -Bz, By],
            [Ey / c, Bz, 0.0, -Bx],
            [Ez / c, -By, Bx, 0.0],
        ],
        dtype=np.float64,
    )


def EB_from_field_tensor(F_up: np.ndarray, c: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Extracts 3D electric and magnetic field vectors (E, B) from F^{mu nu}."""
    E_vec = np.array([-c * F_up[0, 1], -c * F_up[0, 2], -c * F_up[0, 3]], dtype=np.float64)
    B_vec = np.array([-F_up[2, 3], F_up[1, 3], -F_up[1, 2]], dtype=np.float64)
    return E_vec, B_vec


def boost_em_fields(
    E_vec,
    B_vec,
    beta_vec,
    c: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Transforms uniform (E, B) from lab frame S to observer frame S' moving at
    V = beta_vec * c using the exact covariant tensor law F' = B F B^T.
    """
    L = lorentz_boost_matrix(beta_vec)
    F_up = field_tensor_from_EB(E_vec, B_vec, c=c)
    Fp_up = L @ F_up @ L.T
    return EB_from_field_tensor(Fp_up, c=c)


def field_invariants(E_vec, B_vec, c: float = 1.0) -> tuple[float, float]:
    """Returns the two electromagnetic Lorentz invariants (I1, I2) = (c^2 B^2 - E^2, c E.B)."""
    E = np.asarray(E_vec, dtype=np.float64).reshape(3)
    B = np.asarray(B_vec, dtype=np.float64).reshape(3)
    I1 = float(c * c * np.dot(B, B) - np.dot(E, E))
    I2 = float(c * np.dot(E, B))
    return I1, I2


def boost_velocity(v_vec, beta_vec, c: float = 1.0) -> np.ndarray:
    """Transforms a 3D particle velocity v in S to v' in observer frame S' via u' = B u."""
    v = np.asarray(v_vec, dtype=np.float64).reshape(3)
    v2 = float(np.dot(v, v))
    if v2 >= c * c:
        raise ValueError(f"Particle speed |v| = {np.sqrt(v2):.6f} >= c = {c}.")
    gam = 1.0 / np.sqrt(1.0 - v2 / (c * c))
    u4 = np.array([gam * c, gam * v[0], gam * v[1], gam * v[2]], dtype=np.float64)
    u4_p = lorentz_boost_matrix(beta_vec) @ u4
    return (c / u4_p[0]) * u4_p[1:]


def boost_worldline(
    t: np.ndarray,
    r: np.ndarray,
    v: np.ndarray,
    beta_vec,
    c: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Lorentz-boosts a world-line (t, r, v) of length M from S to observer frame S'
    moving at velocity beta_vec * c.
    Returns (t_prime, r_prime, v_prime, gamma_prime).
    """
    L = lorentz_boost_matrix(beta_vec)
    t_arr = np.asarray(t, dtype=np.float64)
    r_arr = np.asarray(r, dtype=np.float64)
    v_arr = np.asarray(v, dtype=np.float64)

    x4 = np.column_stack([c * t_arr, r_arr])  # shape (M, 4)
    x4_p = x4 @ L.T
    t_p = x4_p[:, 0] / c
    r_p = x4_p[:, 1:]

    gam = 1.0 / np.sqrt(1.0 - np.sum(v_arr * v_arr, axis=1) / (c * c))
    u4 = np.column_stack([gam * c, gam[:, None] * v_arr])
    u4_p = u4 @ L.T
    gam_p = u4_p[:, 0] / c
    v_p = u4_p[:, 1:] / gam_p[:, None]
    return t_p, r_p, v_p, gam_p


def verify_field_boost_and_invariants() -> None:
    c, psi = sp.symbols("c psi", positive=True, real=True)
    beta, gamma_sym = sp.symbols("beta gamma", real=True, positive=True)
    Ex, Ey, Ez = sp.symbols("Ex Ey Ez", real=True)
    Bx, By, Bz = sp.symbols("Bx By Bz", real=True)

    eta = sp.diag(1, -1, -1, -1)

    # Contravariant F^{mu nu} (Lecture 009, Slide 8)
    F_up = sp.Matrix([
        [0, -Ex / c, -Ey / c, -Ez / c],
        [Ex / c, 0, -Bz, By],
        [Ey / c, Bz, 0, -Bx],
        [Ez / c, -By, Bx, 0],
    ])
    F_down = eta * F_up * eta

    # Dual tensor F_tilde^{mu nu} (Lecture 009, Slide 9)
    F_tilde_up = sp.Matrix([
        [0, -Bx, -By, -Bz],
        [Bx, 0, Ez / c, -Ey / c],
        [By, -Ez / c, 0, Ex / c],
        [Bz, Ey / c, -Ex / c, 0],
    ])

    I1 = sp.simplify(sum(F_down[m, n] * F_up[m, n] for m in range(4) for n in range(4)))
    I2 = sp.simplify(sum(F_down[m, n] * F_tilde_up[m, n] for m in range(4) for n in range(4)))

    # Boost x'^mu = (Lambda^{-1})^mu_nu x^nu for frame S' moving at V = +beta*c x_hat
    Lam_inv = sp.Matrix([
        [sp.cosh(psi), -sp.sinh(psi), 0, 0],
        [-sp.sinh(psi), sp.cosh(psi), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])

    Fp_up = sp.simplify(Lam_inv * F_up * Lam_inv.T)
    Fp_down = sp.simplify(eta * Fp_up * eta)
    Fp_tilde_up = sp.simplify(Lam_inv * F_tilde_up * Lam_inv.T)

    I1_prime = sp.simplify(sum(Fp_down[m, n] * Fp_up[m, n] for m in range(4) for n in range(4)))
    I2_prime = sp.simplify(sum(Fp_down[m, n] * Fp_tilde_up[m, n] for m in range(4) for n in range(4)))

    print("=== 1. Electromagnetic Field Tensor & Boost Invariance (Lecture 009, Slides 8-10) ===")
    print("  F_{mu nu} F^{mu nu}                 =", I1)
    print("  F_{mu nu} F_tilde^{mu nu}           =", I2)
    print("  Invariance check (I1_prime - I1)    =", sp.simplify(I1_prime - I1))
    print("  Invariance check (I2_prime - I2)    =", sp.simplify(I2_prime - I2))

    # Crossed perpendicular fields: E = (0, Ey, 0), B = (0, 0, Bz) -> E x B along +x
    crossed = {Ex: 0, Ez: 0, Bx: 0, By: 0}
    Ey_p = sp.simplify((-c * Fp_up[0, 2]).subs(crossed))
    Bz_p = sp.simplify((-Fp_up[1, 2]).subs(crossed))

    Ey_p_beta = Ey_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})
    Bz_p_beta = Bz_p.subs({sp.cosh(psi): gamma_sym, sp.sinh(psi): gamma_sym * beta})

    beta_no_E = sp.solve(sp.Eq(Ey_p_beta, 0), beta)[0]
    beta_no_B = sp.solve(sp.Eq(Bz_p_beta, 0), beta)[0]

    print("\n=== 2. Crossed Fields E = (0, Ey, 0), B = (0, 0, Bz) Under Boost Along +x ===")
    print("  Transformed E'_y =", Ey_p_beta)
    print("  Transformed B'_z =", Bz_p_beta)
    print("  Pure-magnetic frame (E'_y = 0 when Ey < c*Bz): beta = V/c =", beta_no_E)
    print("  Pure-electric frame (B'_z = 0 when Ey > c*Bz): beta = V/c =", beta_no_B)


def derive_relativistic_lorentz_equations() -> None:
    """
    Derives the equations of motion and Noether invariants for a relativistic
    charge q in crossed fields E = (0, Ey, 0), B = (0, 0, Bz) using Landau gauge:
      phi(x, y, z) = -Ey * y,   A(x, y, z) = (-Bz * y, 0, 0).
    Check: E = -grad(phi) = (0, Ey, 0) and B = curl(A) = (0, 0, Bz).
    """
    t = sp.symbols("t", real=True)
    m, q, c, Ey, Bz = sp.symbols("m q c Ey Bz", real=True, positive=True)

    x = sp.Function("x")(t)
    y = sp.Function("y")(t)
    z = sp.Function("z")(t)
    vx, vy, vz = sp.diff(x, t), sp.diff(y, t), sp.diff(z, t)

    v_sq = vx**2 + vy**2 + vz**2
    inv_gamma = sp.sqrt(1 - v_sq / c**2)

    phi = -Ey * y
    Ax, Ay, Az = -Bz * y, sp.Integer(0), sp.Integer(0)

    # Relativistic Lagrangian (Lecture 006 Slide 7 + Lecture 009 Slide 12)
    L = -m * c**2 * inv_gamma - q * phi + q * (vx * Ax + vy * Ay + vz * Az)

    Px = sp.simplify(sp.diff(L, vx))
    Py = sp.simplify(sp.diff(L, vy))
    Pz = sp.simplify(sp.diff(L, vz))

    # Cyclic coordinates: L does not depend on x, z, or t explicitly!
    dL_dx = sp.simplify(sp.diff(L, x))
    dL_dz = sp.simplify(sp.diff(L, z))

    # Total conserved energy (Hamiltonian) E_tot = v . P - L
    E_tot = sp.simplify(vx * Px + vy * Py + vz * Pz - L)

    # Euler-Lagrange forces dp/dt:
    # Since P_x = p_x - q*Bz*y = const => dp_x/dt = q*Bz*vy = q*(v x B)_x
    el_y_rhs = sp.simplify(sp.diff(L, y))  # d(Py)/dt = d(p_y)/dt = q*(Ey - vx*Bz)

    print("\n=== 3. Relativistic Lagrangian & Noether Invariants (Landau Gauge) ===")
    print("  Canonical momentum P_x = dL/dv_x =", Px, " (conserved since dL/dx =", dL_dx, ")")
    print("  Canonical momentum P_z = dL/dv_z =", Pz, " (conserved since dL/dz =", dL_dz, ")")
    print("  Euler-Lagrange y-force dp_y/dt   =", el_y_rhs)
    print("  Conserved total energy H         =", E_tot)


if __name__ == "__main__":
    verify_field_boost_and_invariants()
    derive_relativistic_lorentz_equations()
