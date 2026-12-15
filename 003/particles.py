"""
Laboratory Class 003 — Part B: Many Interacting Particles (2D Ring of Coupled Oscillators)
==========================================================================================
Adapted and completed from https://github.com/Mellechowicz/IThPh (001-003/run/particles.py).
Covers Syllabus Laboratory Topic 3:
  "solving equations of motion of many interacting particles"

Demonstrates:
1. Symbolic SymPy derivation of the 2D spring interaction force from the two-body
   potential V_ij = 1/2 * k * (|r_j - r_i| - l0)^2,
2. Compiling and calling `solver/particles_solver.c` (`libparticles_solver.so`) via `ctypes`
   with arbitrary particle masses m_i and spring stiffnesses k_i,
3. Computing exact normal-mode frequencies and eigenvectors via `scipy.linalg.eigh`,
4. Plotting 2D particle trajectories, energy conservation T(t) + V(t) = E, and normal modes,
5. Live Matplotlib `FuncAnimation` via `Animation2D`.
"""

import os
import sys
from ctypes import POINTER, c_double, c_int, cdll
import numpy as np
import sympy as sp
from scipy.linalg import eigh
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
from ccompiler import CSharedLibraryCompiler
from animation import Animation2D, Vector2D


def derive_2d_spring_force_sympy():
    """
    Symbolically derives the force F_i = -grad_{r_i} V_ij between two particles
    connected by a spring of stiffness k and equilibrium length l0 in 2D.
    """
    xi, yi, xj, yj = sp.symbols("x_i y_i x_j y_j", real=True)
    k, l0 = sp.symbols("k l_0", positive=True, real=True)

    dist = sp.sqrt((xj - xi) ** 2 + (yj - yi) ** 2)
    V_ij = sp.Rational(1, 2) * k * (dist - l0) ** 2

    Fx_i = sp.simplify(-sp.diff(V_ij, xi))
    Fy_i = sp.simplify(-sp.diff(V_ij, yi))

    print("=== Symbolic Derivation of 2D Spring Interaction Force (SymPy) ===")
    print("  Pair potential V_ij =", V_ij)
    print("  Force on particle i : F_{i,x} = -dV_ij/dx_i =", Fx_i)
    print("                        F_{i,y} = -dV_ij/dy_i =", Fy_i)
    return sp.lambdify((xi, yi, xj, yj, k, l0), (Fx_i, Fy_i), "numpy")


def load_particles_library():
    """Compiles solver/particles_solver.c and configures ctypes argument types."""
    c_path = os.path.join(os.path.dirname(__file__), "solver", "particles_solver.c")
    lib_path = CSharedLibraryCompiler(source_file=c_path).compile()
    lib = cdll.LoadLibrary(lib_path)

    vec_ptr = POINTER(Vector2D)
    f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
    f64_2d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")

    lib.step_verlet_2d.argtypes = [
        vec_ptr,
        vec_ptr,
        f64_1d,
        f64_1d,
        f64_1d,
        c_double,
        c_double,
        c_double,
        c_int,
        c_int,
    ]
    lib.step_verlet_2d.restype = None

    lib.integrate_ring_verlet_2d.argtypes = [
        vec_ptr,
        vec_ptr,
        f64_1d,
        f64_1d,
        f64_1d,
        c_double,
        c_double,
        c_double,
        c_int,
        c_int,
        f64_2d,
        f64_2d,
        f64_1d,
        f64_1d,
    ]
    lib.integrate_ring_verlet_2d.restype = None
    return lib


def simulate_ring_c(
    lib,
    pos0_xy: np.ndarray,
    vel0_xy: np.ndarray | None = None,
    dt: float = 0.005,
    n_steps: int = 4000,
    masses: float | np.ndarray | None = None,
    k_bond: float | np.ndarray = 12.0,
    k_rad: float = 4.0,
    R0: float = 2.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Plain-NumPy wrapper around `lib.integrate_ring_verlet_2d` (hides `Vector2D` structs)."""
    pos_arr = np.asarray(pos0_xy, dtype=np.float64)
    N = len(pos_arr)
    vel_arr = np.zeros_like(pos_arr) if vel0_xy is None else np.asarray(vel0_xy, dtype=np.float64)
    m_arr = np.ones(N, dtype=np.float64) if masses is None else np.ascontiguousarray(np.broadcast_to(masses, (N,)), dtype=np.float64)
    k_arr = np.ascontiguousarray(np.broadcast_to(k_bond, (N,)), dtype=np.float64)
    l0_arr = np.full(N, 2.0 * R0 * np.sin(np.pi / N), dtype=np.float64)
    VecArr = Vector2D * N
    c_pos = VecArr(*[Vector2D(x=float(p[0]), y=float(p[1])) for p in pos_arr])
    c_vel = VecArr(*[Vector2D(x=float(v[0]), y=float(v[1])) for v in vel_arr])
    traj_x = np.zeros((n_steps + 1, N), dtype=np.float64)
    traj_y = np.zeros((n_steps + 1, N), dtype=np.float64)
    T_hist = np.zeros(n_steps + 1, dtype=np.float64)
    V_hist = np.zeros(n_steps + 1, dtype=np.float64)
    lib.integrate_ring_verlet_2d(
        c_pos, c_vel, m_arr, k_arr, l0_arr, k_rad, R0, dt, n_steps, N, traj_x, traj_y, T_hist, V_hist
    )
    return np.linspace(0.0, n_steps * dt, n_steps + 1), traj_x, traj_y, T_hist, V_hist


def compute_ring_normal_modes(
    masses: np.ndarray,
    k_bonds: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes the 1D circumferential normal-mode angular frequencies `omegas` (length N,
    sorted ascending) and spatial mode matrix `eigvecs` (shape N x N, where column `n`
    is the displacement profile of mode `n`) by solving `K * u = omega^2 * M * u`
    with `scipy.linalg.eigh`.
    """
    N = len(masses)
    K_mat = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        j = (i + 1) % N
        k_val = k_bonds[i]
        K_mat[i, i] += k_val
        K_mat[j, j] += k_val
        K_mat[i, j] -= k_val
        K_mat[j, i] -= k_val

    M_mat = np.diag(masses)
    eigvals, eigvecs = eigh(K_mat, M_mat)
    omegas = np.sqrt(np.maximum(eigvals, 0.0))
    return omegas, eigvecs


def main() -> None:
    pos_args = [a for a in sys.argv[1:] if not a.startswith("-")]
    n_particles = int(pos_args[0]) if pos_args else 12
    n_particles = max(3, min(n_particles, 256))

    derive_2d_spring_force_sympy()
    lib = load_particles_library()

    R0 = 2.0
    k_rad = 4.0
    dt = 0.005
    n_steps = 4000

    chord_l0 = 2.0 * R0 * np.sin(np.pi / n_particles)

    masses = np.ones(n_particles, dtype=np.float64)
    k_bonds = np.full(n_particles, 12.0, dtype=np.float64)
    l0_bonds = np.full(n_particles, chord_l0, dtype=np.float64)

    angles = np.linspace(0.0, 2.0 * np.pi, n_particles, endpoint=False)
    r_init = R0 * (1.0 + 0.14 * np.cos(3.0 * angles))
    dtheta_init = 0.08 * np.sin(2.0 * angles)

    VecArr = Vector2D * n_particles
    pos0 = VecArr(
        *[
            Vector2D(
                x=float(r_init[i] * np.cos(angles[i] + dtheta_init[i])),
                y=float(r_init[i] * np.sin(angles[i] + dtheta_init[i])),
            )
            for i in range(n_particles)
        ]
    )
    vel0 = VecArr(*[Vector2D(x=0.0, y=0.0) for _ in range(n_particles)])

    traj_x = np.zeros((n_steps + 1, n_particles), dtype=np.float64)
    traj_y = np.zeros((n_steps + 1, n_particles), dtype=np.float64)
    T_hist = np.zeros(n_steps + 1, dtype=np.float64)
    V_hist = np.zeros(n_steps + 1, dtype=np.float64)

    lib.integrate_ring_verlet_2d(
        pos0,
        vel0,
        masses,
        k_bonds,
        l0_bonds,
        k_rad,
        R0,
        dt,
        n_steps,
        n_particles,
        traj_x,
        traj_y,
        T_hist,
        V_hist,
    )

    E_tot = T_hist + V_hist
    rel_drift = np.max(np.abs(E_tot - E_tot[0])) / E_tot[0]
    print(f"\n[Coupled Ring] Simulated N = {n_particles} particles for {n_steps} steps (t = {n_steps * dt:.1f} s)")
    print(f"[Coupled Ring] Max relative energy error (Velocity Verlet in C): {rel_drift:.3e}")

    omega_num, _ = compute_ring_normal_modes(masses, k_bonds)

    t_grid = np.linspace(0.0, n_steps * dt, n_steps + 1)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)

    for i in range(n_particles):
        axes[0].plot(traj_x[:, i], traj_y[:, i], lw=1.0, alpha=0.7)
    axes[0].plot(
        np.append(traj_x[0], traj_x[0, 0]),
        np.append(traj_y[0], traj_y[0, 0]),
        "k--",
        lw=1.2,
        alpha=0.6,
        label="Initial ring ($t=0$)",
    )
    axes[0].plot(
        np.append(traj_x[-1], traj_x[-1, 0]),
        np.append(traj_y[-1], traj_y[-1, 0]),
        "b-o",
        ms=5,
        lw=1.5,
        label=f"Final ring ($t={t_grid[-1]:.0f}$ s)",
    )
    axes[0].set_aspect("equal", adjustable="box")
    axes[0].set_xlabel(r"$x$", fontsize=11)
    axes[0].set_ylabel(r"$y$", fontsize=11)
    axes[0].set_title(f"2D Coupled Particle Ring ($N = {n_particles}$)", fontsize=12)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right", fontsize=8.5)

    axes[1].plot(t_grid, T_hist, color="#1f77b4", lw=1.5, label=r"Kinetic Energy $T(t)$")
    axes[1].plot(t_grid, V_hist, color="#ff7f0e", lw=1.5, label=r"Potential Energy $V(t)$")
    axes[1].plot(t_grid, E_tot, "k-", lw=2.0, label=rf"Total $E = T + V$ ($\Delta E/E_0 = {rel_drift:.1e}$)")
    axes[1].set_xlabel(r"Time $t$ [s]", fontsize=11)
    axes[1].set_ylabel("Energy", fontsize=11)
    axes[1].set_title("Energy Exchange & Conservation (C Velocity Verlet)", fontsize=12)
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="center right", fontsize=8.5)

    mode_indices = np.arange(n_particles)
    q_analytical = np.linspace(0, np.pi, 200)
    omega_theory = 2.0 * np.sqrt(k_bonds[0] / masses[0]) * np.sin(q_analytical / 2.0)
    axes[2].plot(
        q_analytical,
        omega_theory,
        "k--",
        lw=1.8,
        label=r"Analytical $\omega(q) = 2\sqrt{k/m}\sin(q/2)$",
    )
    q_discrete = np.sort(2.0 * np.pi * np.minimum(mode_indices, n_particles - mode_indices) / n_particles)
    axes[2].scatter(q_discrete, omega_num, color="crimson", s=55, zorder=5, label="Numerical modes (scipy.linalg.eigh)")
    axes[2].set_xlabel(r"Wavevector $q_n = 2\pi n / N$ [rad]", fontsize=11)
    axes[2].set_ylabel(r"Normal Mode Frequency $\omega_n$ [rad/s]", fontsize=11)
    axes[2].set_title("Ring Normal Modes & Dispersion Relation", fontsize=12)
    axes[2].grid(True, alpha=0.3)
    axes[2].legend(loc="lower right", fontsize=8.5)

    save_path = "coupled_particles_ring.png"
    fig.savefig(save_path, dpi=160)
    print(f"[Coupled Ring] Saved summary plot to {save_path}")

    if "--animate" in sys.argv:
        anim_obj = Animation2D(
            c_pos_arr=pos0,
            c_vel_arr=vel0,
            step_fn=lib.step_verlet_2d,
            mass_arr=masses,
            k_arr=k_bonds,
            l0_arr=l0_bonds,
            k_rad=k_rad,
            R0=R0,
            dt=dt,
            substeps=4,
            n_particles=n_particles,
        )
        anim_obj.create_canvas()
        anim_obj.run_animation(frames=200, interval=25)


if __name__ == "__main__":
    main()
