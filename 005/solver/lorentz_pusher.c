/*
 * Laboratory Class 005 — 3D Relativistic Charged-Particle Pusher in C
 * ===================================================================
 * Integrates relativistic equations of motion in (r, p) phase space:
 *   dr/dt = v = p / (m * gamma),   gamma = sqrt(1 + |p|^2 / (m * c)^2)
 *   dp/dt = q * (E + v x B(r))
 * where B(r) = (0, 0, B0 * (1 + grad_B * y)) supports both uniform crossed
 * fields (grad_B = 0) and spatially inhomogeneous grad-B drift (grad_B != 0).
 */

#include <math.h>
#include <stddef.h>

static void cross3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static void eval_magnetic_field(
    const double r[3],
    const double B_base[3],
    double grad_B,
    double B_out[3]
) {
    B_out[0] = B_base[0];
    B_out[1] = B_base[1];
    B_out[2] = B_base[2] * (1.0 + grad_B * r[1]);
}

void lorentz_rhs_6d(
    const double state[6],
    double dstate[6],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_base[3],
    double grad_B
) {
    const double px = state[3];
    const double py = state[4];
    const double pz = state[5];
    const double mc = m * c;
    const double gamma = sqrt(1.0 + (px * px + py * py + pz * pz) / (mc * mc));
    const double inv_mg = 1.0 / (m * gamma);

    double v[3];
    v[0] = px * inv_mg;
    v[1] = py * inv_mg;
    v[2] = pz * inv_mg;

    double B_loc[3], v_cross_B[3];
    eval_magnetic_field(state, B_base, grad_B, B_loc);
    cross3(v, B_loc, v_cross_B);

    dstate[0] = v[0];
    dstate[1] = v[1];
    dstate[2] = v[2];
    dstate[3] = q * (E_vec[0] + v_cross_B[0]);
    dstate[4] = q * (E_vec[1] + v_cross_B[1]);
    dstate[5] = q * (E_vec[2] + v_cross_B[2]);
}

void integrate_lorentz_rk4(
    const double r0[3],
    const double p0[3],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_base[3],
    double grad_B,
    double dt,
    int n_steps,
    double* traj_out
) {
    double y[6], y_tmp[6];
    double k1[6], k2[6], k3[6], k4[6];

    for (int i = 0; i < 3; ++i) {
        y[i] = r0[i];
        y[3 + i] = p0[i];
    }
    for (int j = 0; j < 6; ++j) {
        traj_out[j] = y[j];
    }

    for (int step = 1; step <= n_steps; ++step) {
        lorentz_rhs_6d(y, k1, q, m, c, E_vec, B_base, grad_B);

        for (int j = 0; j < 6; ++j) y_tmp[j] = y[j] + 0.5 * dt * k1[j];
        lorentz_rhs_6d(y_tmp, k2, q, m, c, E_vec, B_base, grad_B);

        for (int j = 0; j < 6; ++j) y_tmp[j] = y[j] + 0.5 * dt * k2[j];
        lorentz_rhs_6d(y_tmp, k3, q, m, c, E_vec, B_base, grad_B);

        for (int j = 0; j < 6; ++j) y_tmp[j] = y[j] + dt * k3[j];
        lorentz_rhs_6d(y_tmp, k4, q, m, c, E_vec, B_base, grad_B);

        for (int j = 0; j < 6; ++j) {
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            traj_out[step * 6 + j] = y[j];
        }
    }
}

/*
 * Time-symmetric Strang-split Relativistic Boris Pusher (Boris 1970):
 *   1. Half position drift: r^{n+1/2} = r^n + (dt/2) * p^n / (m * gamma^n)
 *   2. Half electric kick : p^- = p^n + (q * dt / 2) * E
 *   3. Norm-preserving magnetic rotation by B(r^{n+1/2}): |p^+|^2 == |p^-|^2,
 *      by the angle 2*atan(|t|) instead of the exact Omega*dt = 2*|t|
 *   4. Half electric kick : p^{n+1} = p^+ + (q * dt / 2) * E
 *   5. Half position drift: r^{n+1} = r^{n+1/2} + (dt/2) * p^{n+1} / (m * gamma^{n+1})
 *
 * Volume-preserving in phase space (but not symplectic): eliminates RK4's
 * artificial gyroradius damping!
 */
static void step_boris_single(
    double r[3],
    double p[3],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_base[3],
    double grad_B,
    double dt
) {
    const double mc2_sq = (m * c) * (m * c);

    /* 1. First half position drift */
    const double p_sq_n = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    const double gam_n = sqrt(1.0 + p_sq_n / mc2_sq);
    const double half_dt_mg_n = 0.5 * dt / (m * gam_n);

    double r_half[3];
    for (int i = 0; i < 3; ++i) {
        r_half[i] = r[i] + half_dt_mg_n * p[i];
    }

    /* 2. Evaluate B at midpoint r^{n+1/2} and apply first half electric impulse */
    double B_loc[3];
    eval_magnetic_field(r_half, B_base, grad_B, B_loc);

    double p_minus[3];
    for (int i = 0; i < 3; ++i) {
        p_minus[i] = p[i] + 0.5 * q * dt * E_vec[i];
    }

    /* 3. Exact norm-preserving Boris rotation */
    const double pm_sq = p_minus[0] * p_minus[0] + p_minus[1] * p_minus[1] + p_minus[2] * p_minus[2];
    const double gam_m = sqrt(1.0 + pm_sq / mc2_sq);
    const double rot_fac = 0.5 * q * dt / (m * gam_m);

    double t_vec[3], s_vec[3];
    for (int i = 0; i < 3; ++i) {
        t_vec[i] = rot_fac * B_loc[i];
    }
    const double t_sq = t_vec[0] * t_vec[0] + t_vec[1] * t_vec[1] + t_vec[2] * t_vec[2];
    const double s_fac = 2.0 / (1.0 + t_sq);
    for (int i = 0; i < 3; ++i) {
        s_vec[i] = s_fac * t_vec[i];
    }

    double pm_cross_t[3], p_prime[3], pp_cross_s[3];
    cross3(p_minus, t_vec, pm_cross_t);
    for (int i = 0; i < 3; ++i) {
        p_prime[i] = p_minus[i] + pm_cross_t[i];
    }
    cross3(p_prime, s_vec, pp_cross_s);

    /* 4. Second half electric impulse */
    for (int i = 0; i < 3; ++i) {
        p[i] = p_minus[i] + pp_cross_s[i] + 0.5 * q * dt * E_vec[i];
    }

    /* 5. Second half position drift */
    const double p_sq_np1 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    const double gam_np1 = sqrt(1.0 + p_sq_np1 / mc2_sq);
    const double half_dt_mg_np1 = 0.5 * dt / (m * gam_np1);

    for (int i = 0; i < 3; ++i) {
        r[i] = r_half[i] + half_dt_mg_np1 * p[i];
    }
}

void integrate_lorentz_boris(
    const double r0[3],
    const double p0[3],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_base[3],
    double grad_B,
    double dt,
    int n_steps,
    double* traj_out
) {
    double r[3] = {r0[0], r0[1], r0[2]};
    double p[3] = {p0[0], p0[1], p0[2]};

    for (int i = 0; i < 3; ++i) {
        traj_out[i] = r[i];
        traj_out[3 + i] = p[i];
    }

    for (int step = 1; step <= n_steps; ++step) {
        step_boris_single(r, p, q, m, c, E_vec, B_base, grad_B, dt);
        for (int i = 0; i < 3; ++i) {
            traj_out[step * 6 + i] = r[i];
            traj_out[step * 6 + 3 + i] = p[i];
        }
    }
}

/*
 * Integrates an ensemble of `n_particles` initial states (r0_batch[k, 3], p0_batch[k, 3])
 * in a single compiled C loop and writes final positions r_final[k, 3].
 */
void batch_drift_boris(
    const double* r0_batch,
    const double* p0_batch,
    int n_particles,
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_base[3],
    double grad_B,
    double dt,
    int n_steps,
    double* r_final_out
) {
    for (int k = 0; k < n_particles; ++k) {
        double r[3] = {r0_batch[3 * k + 0], r0_batch[3 * k + 1], r0_batch[3 * k + 2]};
        double p[3] = {p0_batch[3 * k + 0], p0_batch[3 * k + 1], p0_batch[3 * k + 2]};

        for (int step = 0; step < n_steps; ++step) {
            step_boris_single(r, p, q, m, c, E_vec, B_base, grad_B, dt);
        }

        r_final_out[3 * k + 0] = r[0];
        r_final_out[3 * k + 1] = r[1];
        r_final_out[3 * k + 2] = r[2];
    }
}
