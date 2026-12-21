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


def parallel_frame_boost(E_vec, B_vec, c: float = 1.0) -> np.ndarray:
    """
    Returns the boost velocity beta* (along E x B) to the canonical frame S*
    where E* || B* (or E* = 0 when E.B = 0 and E < cB, or B* = 0 when E > cB).
    Solves beta* / (1 + beta*^2) = |E x cB| / (E^2 + c^2 B^2).
    """
    E = np.asarray(E_vec, dtype=np.float64).reshape(3)
    cB = float(c) * np.asarray(B_vec, dtype=np.float64).reshape(3)
    scale = max(float(np.linalg.norm(E)), float(np.linalg.norm(cB)))
    if scale == 0.0:
        return np.zeros(3, dtype=np.float64)
    e_scaled = E / scale
    b_scaled = cB / scale
    S = np.cross(e_scaled, b_scaled)
    S_norm = float(np.linalg.norm(S))
    denom = float(np.dot(e_scaled, e_scaled) + np.dot(b_scaled, b_scaled))
    kappa = S_norm / denom
    if kappa <= 1e-15:
        return np.zeros(3, dtype=np.float64)
    if kappa >= 0.5 - 1e-14:
        raise ValueError("Null electromagnetic field (E = cB and E perp B): no rest/parallel frame exists.")
    beta_mag = 2.0 * kappa / (1.0 + np.sqrt(1.0 - 4.0 * kappa * kappa))
    return beta_mag * (S / S_norm)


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


def verify_symbolic_relativity() -> None:
    """Symbolic SymPy proofs of metric preservation, field invariants, parallel boost & EOM."""
    c, q, m = sp.symbols("c q m", positive=True, real=True)
    psi, theta = sp.symbols("psi theta", real=True)
    Ex, Ey, Ez, Bx, By, Bz = sp.symbols("Ex Ey Ez Bx By Bz", real=True)
    vx, vy, vz = sp.symbols("vx vy vz", real=True)
    gam = sp.symbols("gamma", positive=True, real=True)

    eta = sp.diag(1, -1, -1, -1)

    # 1. Oblique 2D Lorentz boost in the x-y plane: R(-theta) B_x(psi) R(theta)
    R_rot = sp.Matrix([
        [1, 0, 0, 0],
        [0, sp.cos(theta), sp.sin(theta), 0],
        [0, -sp.sin(theta), sp.cos(theta), 0],
        [0, 0, 0, 1],
    ])
    B_x = sp.Matrix([
        [sp.cosh(psi), -sp.sinh(psi), 0, 0],
        [-sp.sinh(psi), sp.cosh(psi), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    B_oblique = R_rot.T * B_x * R_rot
    metric_err = sp.trigsimp(B_oblique.T * eta * B_oblique - eta)

    # 2. Field tensor F^{mu nu} and dual F_tilde^{mu nu} (Lecture 009, Slides 8-9)
    F_up = sp.Matrix([
        [0, -Ex / c, -Ey / c, -Ez / c],
        [Ex / c, 0, -Bz, By],
        [Ey / c, Bz, 0, -Bx],
        [Ez / c, -By, Bx, 0],
    ])
    F_tilde_up = sp.Matrix([
        [0, -Bx, -By, -Bz],
        [Bx, 0, Ez / c, -Ey / c],
        [By, -Ez / c, 0, Ex / c],
        [Bz, Ey / c, -Ex / c, 0],
    ])

    def calc_invariants(F_mat, Ft_mat):
        Fd = eta * F_mat * eta
        i1 = sp.Rational(1, 2) * c**2 * sum(Fd[i, j] * F_mat[i, j] for i in range(4) for j in range(4))
        i2 = -sp.Rational(1, 4) * c**2 * sum(Fd[i, j] * Ft_mat[i, j] for i in range(4) for j in range(4))
        return sp.trigsimp(sp.expand(i1)), sp.trigsimp(sp.expand(i2))

    I1, I2 = calc_invariants(F_up, F_tilde_up)
    # Any 3D boost B(beta) = R^T B_x R is generated by spatial rotations R and 1D boosts B_x
    I1_boost, I2_boost = calc_invariants(B_x * F_up * B_x.T, B_x * F_tilde_up * B_x.T)
    I1_rot, I2_rot = calc_invariants(R_rot * F_up * R_rot.T, R_rot * F_tilde_up * R_rot.T)

    print("=== 1. Oblique Lorentz Boost & EM Field Invariants (SymPy) ===")
    print("  Metric check B^T eta B - eta = 0 :", metric_err == sp.zeros(4))
    print("  Invariant I1 = (c^2/2) F_mn F^mn =", I1)
    print("  Invariant I2 = -(c^2/4) F F~     =", I2)
    print("  Boost check (I1_boost - I1, I2_boost - I2) :", sp.simplify(I1_boost - I1), sp.simplify(I2_boost - I2))
    print("  Rotation check (I1_rot - I1, I2_rot - I2)  :", sp.simplify(I1_rot - I1), sp.simplify(I2_rot - I2))

    # 3. Parallel-field frame (E* || B*) for general E = (0, Ey, Ez), B = (0, 0, Bz)
    beta_s, gam_b = sp.symbols("beta gamma_b", real=True, positive=True)
    Fp_x = sp.simplify((B_x * F_up * B_x.T).subs({Ex: 0, Bx: 0, By: 0}))
    Ep = sp.Matrix([-c * Fp_x[0, 1], -c * Fp_x[0, 2], -c * Fp_x[0, 3]])
    Bp = sp.Matrix([-Fp_x[2, 3], Fp_x[1, 3], -Fp_x[1, 2]])
    # E' x B' has only an x-component!
    cross_x = sp.expand(Ep.cross(Bp)[0]).subs({sp.cosh(psi): gam_b, sp.sinh(psi): gam_b * beta_s})
    cross_poly = sp.simplify(cross_x / gam_b**2)
    print("\n=== 2. Parallel-Field Boost Condition E' x B' = 0 (E = (0, Ey, Ez), B = (0, 0, Bz)) ===")
    print("  (E' x B')_x / gamma_b^2 =", cross_poly)
    print("  Condition: beta / (1 + beta^2) = (Ey * c * Bz) / (Ey^2 + Ez^2 + c^2 * Bz^2)")

    # 4. Covariant Lorentz force m du^mu/dtau = q F^mu_alpha u^alpha
    F_mixed = F_up * eta
    u_vec = sp.Matrix([gam * c, gam * vx, gam * vy, gam * vz])
    rhs_4 = sp.simplify((q / m) * F_mixed * u_vec)
    print("\n=== 3. Covariant Lorentz Equation m du^mu/dtau = q F^mu_alpha u^alpha ===")
    print("  mu = 0 (power / c) :", sp.simplify(rhs_4[0] * m / gam))
    print("  mu = 1 (dp_x / dt) :", sp.simplify(rhs_4[1] * m / gam))
    print("  mu = 2 (dp_y / dt) :", sp.simplify(rhs_4[2] * m / gam))
    print("  mu = 3 (dp_z / dt) :", sp.simplify(rhs_4[3] * m / gam))


if __name__ == "__main__":
    verify_symbolic_relativity()
