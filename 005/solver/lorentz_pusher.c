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
