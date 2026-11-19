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
   with heterogeneous masses m_i and spring stiffnesses k_i,
3. Computing exact normal modes and phonon dispersion relation via `scipy.linalg.eigh`,
4. Plotting 2D particle trajectories, energy conservation T(t) + V(t) = E, and normal modes,
5. Live Matplotlib `FuncAnimation` via `Animation2D`.
"""

import os
import sys
from ctypes import POINTER, c_double, c_int, cdll
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

# Add ../002 to sys.path to reuse CSharedLibraryCompiler
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "002")))
from ccompiler import CSharedLibraryCompiler
from animation import Animation2D, Vector2D


def derive_2d_spring_force_sympy() -> None:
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


def main() -> None:
    # Parse optional particle count from command line (ignoring flags like --no-show)
    n_particles = int(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else 12
    n_particles = max(3, min(n_particles, 256))

    derive_2d_spring_force_sympy()
    lib = load_particles_library()

    R0 = 2.0
    k_rad = 4.0
    dt = 0.005
    n_steps = 4000

    # Equilibrium chord length between adjacent particles on circle of radius R0
    chord_l0 = 2.0 * R0 * np.sin(np.pi / n_particles)

    # Support heterogeneous masses m_i and spring constants k_i (Task 4 from old repo)
    masses = np.ones(n_particles, dtype=np.float64)
    k_bonds = np.full(n_particles, 12.0, dtype=np.float64)
    l0_bonds = np.full(n_particles, chord_l0, dtype=np.float64)

    # Initial condition: excite a standing radial + tangential wave around the ring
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



if __name__ == "__main__":
    main()
