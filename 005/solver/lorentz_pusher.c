/*
 * Laboratory Class 005 — Relativistic EM Particle Pushers & 4-Vector Boosts in C
 * ===============================================================================
 * Provides three compiled C integrators + a fast 4-vector Lorentz booster:
 *   1. `integrate_lorentz_rk4`         : Coordinate-time t 4th-order RK4 in (r, p),
 *                                        also recording proper time tau(t).
 *   2. `integrate_lorentz_boris`       : Time-symmetric, volume-preserving Relativistic
 *                                        Boris pusher (not symplectic; for E = 0 its
 *                                        energy error vanishes up to round-off).
 *   3. `integrate_covariant_tau_rk4`   : Manifestly covariant 4-vector RK4 in invariant
 *                                        proper time tau:
 *                                          dx^mu / dtau = u^mu
 *                                          du^mu / dtau = (q / m) F^mu_alpha u^alpha
 *                                        Shared tau grid across every relativistic observer!
 *   4. `boost_worldline_4vec_c`        : Applies a 4x4 Lorentz matrix B to an array of
 *                                        4-positions x^mu and 4-velocities u^mu.
 */

#include <math.h>
#include <stddef.h>

static void cross3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static void lorentz_rhs_7d(
    const double state[7],
    double dstate[7],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_vec[3]
) {
    const double px = state[3];
    const double py = state[4];
    const double pz = state[5];
    const double mc = m * c;
    const double gamma = sqrt(1.0 + (px * px + py * py + pz * pz) / (mc * mc));
    const double inv_mg = 1.0 / (m * gamma);

    double v[3], v_cross_B[3];
    v[0] = px * inv_mg;
    v[1] = py * inv_mg;
    v[2] = pz * inv_mg;
    cross3(v, B_vec, v_cross_B);

    dstate[0] = v[0];
    dstate[1] = v[1];
    dstate[2] = v[2];
    dstate[3] = q * (E_vec[0] + v_cross_B[0]);
    dstate[4] = q * (E_vec[1] + v_cross_B[1]);
    dstate[5] = q * (E_vec[2] + v_cross_B[2]);
    dstate[6] = 1.0 / gamma;
}

void integrate_lorentz_rk4(
    const double r0[3],
    const double p0[3],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_vec[3],
    double dt,
    int n_steps,
    double* traj_out,
    double* tau_out
) {
    if (n_steps < 0) return;
    double y[7], y_tmp[7];
    double k1[7], k2[7], k3[7], k4[7];

    for (int i = 0; i < 3; ++i) {
        y[i] = r0[i];
        y[3 + i] = p0[i];
    }
    y[6] = 0.0;

    for (int j = 0; j < 6; ++j) traj_out[j] = y[j];
    tau_out[0] = 0.0;

    for (int step = 1; step <= n_steps; ++step) {
        lorentz_rhs_7d(y, k1, q, m, c, E_vec, B_vec);

        for (int j = 0; j < 7; ++j) y_tmp[j] = y[j] + 0.5 * dt * k1[j];
        lorentz_rhs_7d(y_tmp, k2, q, m, c, E_vec, B_vec);

        for (int j = 0; j < 7; ++j) y_tmp[j] = y[j] + 0.5 * dt * k2[j];
        lorentz_rhs_7d(y_tmp, k3, q, m, c, E_vec, B_vec);

        for (int j = 0; j < 7; ++j) y_tmp[j] = y[j] + dt * k3[j];
        lorentz_rhs_7d(y_tmp, k4, q, m, c, E_vec, B_vec);

        for (int j = 0; j < 7; ++j) {
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }
        for (int j = 0; j < 6; ++j) traj_out[step * 6 + j] = y[j];
        tau_out[step] = y[6];
    }
}

/*
 * Time-symmetric Strang-split Relativistic Boris Pusher (Boris 1970):
 *   1. Half position drift: r^{n+1/2} = r^n + (dt/2) * p^n / (m * gamma^n)
 *   2. Half electric kick : p^- = p^n + (q * dt / 2) * E
 *   3. Exact orthogonal 3D magnetic rotation by B: |p^+|^2 == |p^-|^2 to
 *      machine precision (angle 2*atan(|t|) vs exact 2*|t|).
 *   4. Half electric kick : p^{n+1} = p^+ + (q * dt / 2) * E
 *   5. Half position drift: r^{n+1} = r^{n+1/2} + (dt/2) * p^{n+1} / (m * gamma^{n+1})
 *
 * Volume-preserving in phase space (not symplectic); for E = 0, energy error
 * vanishes up to round-off even over hundreds of thousands of ultra-relativistic steps.
 */
void integrate_lorentz_boris(
    const double r0[3],
    const double p0[3],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_vec[3],
    double dt,
    int n_steps,
    double* traj_out,
    double* tau_out
) {
    if (n_steps < 0) return;
    double r[3] = {r0[0], r0[1], r0[2]};
    double p[3] = {p0[0], p0[1], p0[2]};
    const double mc2_sq = (m * c) * (m * c);
    const double half_qdt = 0.5 * q * dt;
    double tau = 0.0;

    for (int i = 0; i < 3; ++i) {
        traj_out[i] = r[i];
        traj_out[3 + i] = p[i];
    }
    tau_out[0] = 0.0;

    double gam_n = sqrt(1.0 + (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) / mc2_sq);

    for (int step = 1; step <= n_steps; ++step) {
        const double half_dt_mg_n = 0.5 * dt / (m * gam_n);
        double r_half[3];
        for (int i = 0; i < 3; ++i) r_half[i] = r[i] + half_dt_mg_n * p[i];

        double p_minus[3];
        for (int i = 0; i < 3; ++i) p_minus[i] = p[i] + half_qdt * E_vec[i];

        const double pm_sq = p_minus[0] * p_minus[0] + p_minus[1] * p_minus[1] + p_minus[2] * p_minus[2];
        const double gam_minus = sqrt(1.0 + pm_sq / mc2_sq);
        const double t_scale = half_qdt / (m * gam_minus);

        double t_vec[3], s_vec[3];
        for (int i = 0; i < 3; ++i) t_vec[i] = t_scale * B_vec[i];
        const double t_sq = t_vec[0] * t_vec[0] + t_vec[1] * t_vec[1] + t_vec[2] * t_vec[2];
        const double s_scale = 2.0 / (1.0 + t_sq);
        for (int i = 0; i < 3; ++i) s_vec[i] = s_scale * t_vec[i];

        double pm_x_t[3], p_prime[3], pp_x_s[3], p_plus[3];
        cross3(p_minus, t_vec, pm_x_t);
        for (int i = 0; i < 3; ++i) p_prime[i] = p_minus[i] + pm_x_t[i];

        cross3(p_prime, s_vec, pp_x_s);
        for (int i = 0; i < 3; ++i) p_plus[i] = p_minus[i] + pp_x_s[i];

        for (int i = 0; i < 3; ++i) p[i] = p_plus[i] + half_qdt * E_vec[i];

        const double gam_next = sqrt(1.0 + (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) / mc2_sq);
        const double half_dt_mg_next = 0.5 * dt / (m * gam_next);
        for (int i = 0; i < 3; ++i) r[i] = r_half[i] + half_dt_mg_next * p[i];

        /* Trapezoidal proper-time increment dtau = dt / gamma */
        tau += 0.5 * dt * (1.0 / gam_n + 1.0 / gam_next);
        gam_n = gam_next;

        for (int i = 0; i < 3; ++i) {
            traj_out[step * 6 + i] = r[i];
            traj_out[step * 6 + 3 + i] = p[i];
        }
        tau_out[step] = tau;
    }
}

/*
 * Covariant 4-vector RHS in invariant proper time tau:
 *   dx^mu / dtau = u^mu
 *   du^mu / dtau = (q / m) * F^mu_alpha * u^alpha
 * with mixed tensor F^mu_alpha = F^{mu nu} eta_{nu alpha}, eta = diag(+1,-1,-1,-1).
 */
static void covariant_rhs_8d(
    const double state[8],
    double dstate[8],
    double q_over_m,
    double c,
    const double E_vec[3],
    const double B_vec[3]
) {
    const double u0 = state[4];
    const double ux = state[5];
    const double uy = state[6];
    const double uz = state[7];
    const double Ex = E_vec[0], Ey = E_vec[1], Ez = E_vec[2];
    const double Bx = B_vec[0], By = B_vec[1], Bz = B_vec[2];

    dstate[0] = u0;
    dstate[1] = ux;
    dstate[2] = uy;
    dstate[3] = uz;

    dstate[4] = q_over_m * (Ex * ux + Ey * uy + Ez * uz) / c;
    dstate[5] = q_over_m * (Ex * u0 / c + Bz * uy - By * uz);
    dstate[6] = q_over_m * (Ey * u0 / c - Bz * ux + Bx * uz);
    dstate[7] = q_over_m * (Ez * u0 / c + By * ux - Bx * uy);
}

void integrate_covariant_tau_rk4(
    const double x0_4[4],
    const double u0_4[4],
    double q,
    double m,
    double c,
    const double E_vec[3],
    const double B_vec[3],
    double dtau,
    int n_steps,
    double* state8_out
) {
    if (n_steps < 0) return;
    double y[8], y_tmp[8];
    double k1[8], k2[8], k3[8], k4[8];
    const double q_over_m = q / m;

    for (int i = 0; i < 4; ++i) {
        y[i] = x0_4[i];
        y[4 + i] = u0_4[i];
    }
    for (int j = 0; j < 8; ++j) state8_out[j] = y[j];

    for (int step = 1; step <= n_steps; ++step) {
        covariant_rhs_8d(y, k1, q_over_m, c, E_vec, B_vec);

        for (int j = 0; j < 8; ++j) y_tmp[j] = y[j] + 0.5 * dtau * k1[j];
        covariant_rhs_8d(y_tmp, k2, q_over_m, c, E_vec, B_vec);

        for (int j = 0; j < 8; ++j) y_tmp[j] = y[j] + 0.5 * dtau * k2[j];
        covariant_rhs_8d(y_tmp, k3, q_over_m, c, E_vec, B_vec);

        for (int j = 0; j < 8; ++j) y_tmp[j] = y[j] + dtau * k3[j];
        covariant_rhs_8d(y_tmp, k4, q_over_m, c, E_vec, B_vec);

        for (int j = 0; j < 8; ++j) {
            y[j] += (dtau / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            state8_out[step * 8 + j] = y[j];
        }
    }
}

void boost_worldline_4vec_c(
    const double B_mat[16],
    const double* state8_in,
    double* state8_out,
    int n_points
) {
    if (n_points <= 0) return;
    for (int idx = 0; idx < n_points; ++idx) {
        const double* xin = state8_in + idx * 8;
        const double* uin = xin + 4;
        double* xout = state8_out + idx * 8;
        double* uout = xout + 4;

        for (int mu = 0; mu < 4; ++mu) {
            const double* row = B_mat + mu * 4;
            xout[mu] = row[0] * xin[0] + row[1] * xin[1] + row[2] * xin[2] + row[3] * xin[3];
            uout[mu] = row[0] * uin[0] + row[1] * uin[1] + row[2] * uin[2] + row[3] * uin[3];
        }
    }
}
