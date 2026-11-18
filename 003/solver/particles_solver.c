/*
 * Laboratory Class 003 — Part B: Many Interacting Particles (2D Coupled Ring)
 * ===========================================================================
 * Adapted and completed from https://github.com/Mellechowicz/IThPh (001-003 solver.c).
 *
 * Models N material points in 2D with positions r_i = (x_i, y_i) and masses m_i
 * arranged on a ring of equilibrium radius R0:
 *   1. Nearest-neighbor springs of stiffness k_i and rest length l0_i connecting
 *      particle i and (i + 1) % N:
 *        V_bond = sum_{i=0}^{N-1} 1/2 * k_i * (|r_{(i+1)%N} - r_i| - l0_i)^2
 *   2. Optional radial tether of stiffness k_rad keeping the ring centered at R0:
 *        V_rad  = sum_{i=0}^{N-1} 1/2 * k_rad * (|r_i| - R0)^2
 */

#include <math.h>
#include <stddef.h>

typedef struct {
    double x;
    double y;
} Vector2D;

static void compute_forces_2d(
    const Vector2D* pos,
    const double* k_bond,
    const double* l0_bond,
    double k_rad,
    double R0,
    int N,
    Vector2D* forces,
    double* out_potential
) {
    for (int i = 0; i < N; ++i) {
        forces[i].x = 0.0;
        forces[i].y = 0.0;
    }
    double V_total = 0.0;

    /* 1. Nearest-neighbor spring interactions around the closed ring */
    if (N > 1) {
        for (int i = 0; i < N; ++i) {
            int j = (i + 1) % N;
            double dx = pos[j].x - pos[i].x;
            double dy = pos[j].y - pos[i].y;
            double dist = sqrt(dx * dx + dy * dy);
            if (dist > 1e-12) {
                double stretch = dist - l0_bond[i];
                double f_mag = k_bond[i] * stretch / dist;
                double fx = f_mag * dx;
                double fy = f_mag * dy;

                forces[i].x += fx;
                forces[i].y += fy;
                forces[j].x -= fx;
                forces[j].y -= fy;

                V_total += 0.5 * k_bond[i] * stretch * stretch;
            }
        }
    }

    /* 2. Radial confining spring towards circle of radius R0 */
    if (k_rad > 0.0) {
        for (int i = 0; i < N; ++i) {
            double r = sqrt(pos[i].x * pos[i].x + pos[i].y * pos[i].y);
            if (r > 1e-12) {
                double dr = r - R0;
                double f_rad = -k_rad * dr / r;
                forces[i].x += f_rad * pos[i].x;
                forces[i].y += f_rad * pos[i].y;
                V_total += 0.5 * k_rad * dr * dr;
            }
        }
    }

    if (out_potential) {
        *out_potential = V_total;
    }
}

/*
 * Advances the N-particle 2D system in place by `n_substeps` using symplectic
 * Velocity Verlet integration. Used both for batch simulation and live animation.
 */
void step_verlet_2d(
    Vector2D* pos,
    Vector2D* vel,
    const double* mass,
    const double* k_bond,
    const double* l0_bond,
    double k_rad,
    double R0,
    double dt,
    int n_substeps,
    int N
) {
    if (N <= 0 || N > 4096) return;
    Vector2D forces[4096];
    Vector2D new_forces[4096];

    compute_forces_2d(pos, k_bond, l0_bond, k_rad, R0, N, forces, NULL);

    for (int step = 0; step < n_substeps; ++step) {
        for (int i = 0; i < N; ++i) {
            double inv_m = 1.0 / mass[i];
            pos[i].x += vel[i].x * dt + 0.5 * forces[i].x * inv_m * dt * dt;
            pos[i].y += vel[i].y * dt + 0.5 * forces[i].y * inv_m * dt * dt;
        }

        compute_forces_2d(pos, k_bond, l0_bond, k_rad, R0, N, new_forces, NULL);

        for (int i = 0; i < N; ++i) {
            double inv_m = 1.0 / mass[i];
            vel[i].x += 0.5 * (forces[i].x + new_forces[i].x) * inv_m * dt;
            vel[i].y += 0.5 * (forces[i].y + new_forces[i].y) * inv_m * dt;
            forces[i] = new_forces[i];
        }
    }
}

/*
 * Integrates the N-particle ring for `n_steps` and records full trajectories
 * plus kinetic energy T(t) and potential energy V(t) at every step.
 */
void integrate_ring_verlet_2d(
    const Vector2D* pos0,
    const Vector2D* vel0,
    const double* mass,
    const double* k_bond,
    const double* l0_bond,
    double k_rad,
    double R0,
    double dt,
    int n_steps,
    int N,
    double* traj_x_out,
    double* traj_y_out,
    double* T_out,
    double* V_out
) {
    if (N <= 0 || N > 4096) return;
    Vector2D pos[4096];
    Vector2D vel[4096];
    Vector2D forces[4096];
    Vector2D new_forces[4096];

    for (int i = 0; i < N; ++i) {
        pos[i] = pos0[i];
        vel[i] = vel0[i];
        traj_x_out[i] = pos[i].x;
        traj_y_out[i] = pos[i].y;
    }

    double V_curr = 0.0;
    compute_forces_2d(pos, k_bond, l0_bond, k_rad, R0, N, forces, &V_curr);

    double T_curr = 0.0;
    for (int i = 0; i < N; ++i) {
        T_curr += 0.5 * mass[i] * (vel[i].x * vel[i].x + vel[i].y * vel[i].y);
    }
    T_out[0] = T_curr;
    V_out[0] = V_curr;

    for (int step = 1; step <= n_steps; ++step) {
        for (int i = 0; i < N; ++i) {
            double inv_m = 1.0 / mass[i];
            pos[i].x += vel[i].x * dt + 0.5 * forces[i].x * inv_m * dt * dt;
            pos[i].y += vel[i].y * dt + 0.5 * forces[i].y * inv_m * dt * dt;
        }

        compute_forces_2d(pos, k_bond, l0_bond, k_rad, R0, N, new_forces, &V_curr);

        T_curr = 0.0;
        for (int i = 0; i < N; ++i) {
            double inv_m = 1.0 / mass[i];
            vel[i].x += 0.5 * (forces[i].x + new_forces[i].x) * inv_m * dt;
            vel[i].y += 0.5 * (forces[i].y + new_forces[i].y) * inv_m * dt;
            forces[i] = new_forces[i];

            traj_x_out[step * N + i] = pos[i].x;
            traj_y_out[step * N + i] = pos[i].y;
            T_curr += 0.5 * mass[i] * (vel[i].x * vel[i].x + vel[i].y * vel[i].y);
        }
        T_out[step] = T_curr;
        V_out[step] = V_curr;
    }
}
