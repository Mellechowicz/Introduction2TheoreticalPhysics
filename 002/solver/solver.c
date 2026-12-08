/*
 * Laboratory Class 002 — C Reference ODE Solvers for Theoretical Physics
 * ======================================================================
 * Adapted and expanded from https://github.com/Mellechowicz/IThPh (001 & 002 solver.c).
 *
 * Compile manually to a shared library:
 *   gcc -O3 -Wall -Wextra -pedantic -shared -fPIC solver.c -o libsolver.so -lm
 * or automatically from Python using `CSharedLibraryCompiler` (ccompiler.py).
 */

#include <math.h>
#include <stddef.h>

/* ==========================================================================
 * PART 1: 1D Harmonic & Anharmonic (Duffing) Oscillator
 *   L = 1/2 m x_dot^2 - (1/2 k x^2 + 1/4 m alpha x^4)
 *   Equation of Motion: x_ddot = -(k / m) * x - alpha * x^3
 * ========================================================================== */

static inline double accel_1d(double x, double k, double m, double alpha) {
    return -(k / m) * x - alpha * x * x * x;
}

/*
 * 1. Explicit Euler Method (1st-order, non-symplectic, unconditionally unstable
 *    for undamped oscillators: energy grows exponentially with t).
 */
void integrate_euler_1d(
    double x0,
    double v0,
    double k,
    double m,
    double alpha,
    double dt,
    int n_steps,
    double* x_out,
    double* v_out
) {
    double x = x0;
    double v = v0;
    x_out[0] = x;
    v_out[0] = v;

    for (int i = 1; i <= n_steps; ++i) {
        double a = accel_1d(x, k, m, alpha);
        double x_next = x + v * dt;
        double v_next = v + a * dt;
        x = x_next;
        v = v_next;
        x_out[i] = x;
        v_out[i] = v;
    }
}

/*
 * 2. Velocity Verlet Method (2nd-order, symplectic: preserves phase-space area
 *    and, for a fixed dt, keeps the energy error bounded over exponentially
 *    long times, t ~ exp(c / dt)).
 */
void integrate_verlet_1d(
    double x0,
    double v0,
    double k,
    double m,
    double alpha,
    double dt,
    int n_steps,
    double* x_out,
    double* v_out
) {
    double x = x0;
    double v = v0;
    double a = accel_1d(x, k, m, alpha);
    x_out[0] = x;
    v_out[0] = v;

    for (int i = 1; i <= n_steps; ++i) {
        double x_next = x + v * dt + 0.5 * a * dt * dt;
        double a_next = accel_1d(x_next, k, m, alpha);
        double v_next = v + 0.5 * (a + a_next) * dt;
        x = x_next;
        v = v_next;
        a = a_next;
        x_out[i] = x;
        v_out[i] = v;
    }
}

/*
 * 3. Classical 4th-Order Runge-Kutta Method (RK4, local error O(dt^5),
 *    global error O(dt^4)).
 */
void integrate_rk4_1d(
    double x0,
    double v0,
    double k,
    double m,
    double alpha,
    double dt,
    int n_steps,
    double* x_out,
    double* v_out
) {
    double x = x0;
    double v = v0;
    x_out[0] = x;
    v_out[0] = v;

    for (int i = 1; i <= n_steps; ++i) {
        double k1_x = v;
        double k1_v = accel_1d(x, k, m, alpha);

        double k2_x = v + 0.5 * dt * k1_v;
        double k2_v = accel_1d(x + 0.5 * dt * k1_x, k, m, alpha);

        double k3_x = v + 0.5 * dt * k2_v;
        double k3_v = accel_1d(x + 0.5 * dt * k2_x, k, m, alpha);

        double k4_x = v + dt * k3_v;
        double k4_v = accel_1d(x + dt * k3_x, k, m, alpha);

        x += (dt / 6.0) * (k1_x + 2.0 * k2_x + 2.0 * k3_x + k4_x);
        v += (dt / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);

        x_out[i] = x;
        v_out[i] = v;
    }
}

/* ==========================================================================
 * PART 2: Plane Double Pendulum (Lecture 001 Ex. 3 & Lecture 003 Slide 16)
 *   State vector y = [q1, q2, dq1, dq2]
 *   Parameters params = [g, l1, l2, m1, m2] (alphabetical, matching LagrangianToC)
 * ========================================================================== */

void double_pendulum_rhs(
    const double* y,
    double* dydt,
    double t,
    const double* params
) {
    (void)t;
    const double g  = params[0];
    const double l1 = params[1];
    const double l2 = params[2];
    const double m1 = params[3];
    const double m2 = params[4];

    const double q1  = y[0];
    const double q2  = y[1];
    const double dq1 = y[2];
    const double dq2 = y[3];

    const double delta = q1 - q2;
    const double s_delta = sin(delta);
    const double c_delta = cos(delta);
    const double denom = l1 * (2.0 * m1 + m2 - m2 * cos(2.0 * delta));
    const double denom2 = l2 * (2.0 * m1 + m2 - m2 * cos(2.0 * delta));

    dydt[0] = dq1;
    dydt[1] = dq2;

    dydt[2] = (
        -g * (2.0 * m1 + m2) * sin(q1)
        - m2 * g * sin(q1 - 2.0 * q2)
        - 2.0 * s_delta * m2 * (dq2 * dq2 * l2 + dq1 * dq1 * l1 * c_delta)
    ) / denom;

    dydt[3] = (
        2.0 * s_delta * (
            dq1 * dq1 * l1 * (m1 + m2)
            + g * (m1 + m2) * cos(q1)
            + dq2 * dq2 * l2 * m2 * c_delta
        )
    ) / denom2;
}

void double_pendulum_integrate_rk4(
    const double* y0,
    double dt,
    int n_steps,
    const double* params,
    double* traj_out
) {
    double y[4], y_tmp[4];
    double k1[4], k2[4], k3[4], k4[4];

    for (int j = 0; j < 4; ++j) {
        y[j] = y0[j];
        traj_out[j] = y0[j];
    }

    for (int step = 1; step <= n_steps; ++step) {
        double t = (step - 1) * dt;
        double_pendulum_rhs(y, k1, t, params);

        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + 0.5 * dt * k1[j];
        double_pendulum_rhs(y_tmp, k2, t + 0.5 * dt, params);

        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + 0.5 * dt * k2[j];
        double_pendulum_rhs(y_tmp, k3, t + 0.5 * dt, params);

        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + dt * k3[j];
        double_pendulum_rhs(y_tmp, k4, t + dt, params);

        for (int j = 0; j < 4; ++j) {
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
            traj_out[step * 4 + j] = y[j];
        }
    }
}

/*
 * Computes Poincaré section crossings (Lecture 003, Slide 16):
 * Records (q2 wrapped to [-pi, pi], p2) whenever q1 crosses 0 with dq1 > 0.
 * Returns the number of crossings recorded.
 */
int double_pendulum_poincare_rk4(
    const double* y0,
    double dt,
    int n_steps,
    const double* params,
    double* out_q2,
    double* out_p2,
    int max_crossings
) {
    const double l1 = params[1];
    const double l2 = params[2];
    const double m2 = params[4];
    const double pi = 3.14159265358979323846;

    double y[4], y_prev[4], y_tmp[4];
    double k1[4], k2[4], k3[4], k4[4];

    for (int j = 0; j < 4; ++j) y[j] = y0[j];

    int count = 0;
    for (int step = 1; step <= n_steps; ++step) {
        for (int j = 0; j < 4; ++j) y_prev[j] = y[j];

        double t = (step - 1) * dt;
        double_pendulum_rhs(y, k1, t, params);
        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + 0.5 * dt * k1[j];
        double_pendulum_rhs(y_tmp, k2, t + 0.5 * dt, params);
        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + 0.5 * dt * k2[j];
        double_pendulum_rhs(y_tmp, k3, t + 0.5 * dt, params);
        for (int j = 0; j < 4; ++j) y_tmp[j] = y[j] + dt * k3[j];
        double_pendulum_rhs(y_tmp, k4, t + dt, params);

        for (int j = 0; j < 4; ++j) {
            y[j] += (dt / 6.0) * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
        }

        /* Detect crossing q1 = 0 (modulo 2*pi) with dq1 > 0 */
        double q1_prev = remainder(y_prev[0], 2.0 * pi);
        double q1_curr = remainder(y[0], 2.0 * pi);

        if (q1_prev < 0.0 && q1_curr >= 0.0 && (q1_curr - q1_prev) < pi && y[2] > 0.0) {
            double frac = -q1_prev / (q1_curr - q1_prev);
            double q1_c  = 0.0;
            double q2_c  = y_prev[1] + frac * (y[1] - y_prev[1]);
            double dq1_c = y_prev[2] + frac * (y[2] - y_prev[2]);
            double dq2_c = y_prev[3] + frac * (y[3] - y_prev[3]);

            /* Canonical momentum p2 = dL/d(dq2) = m2*l2^2*dq2 + m2*l1*l2*dq1*cos(q1 - q2) */
            double p2_c = m2 * l2 * l2 * dq2_c + m2 * l1 * l2 * dq1_c * cos(q1_c - q2_c);
            double q2_wrapped = remainder(q2_c, 2.0 * pi);

            if (count < max_crossings) {
                out_q2[count] = q2_wrapped;
                out_p2[count] = p2_c;
                count++;
            }
        }
    }
    return count;
}
