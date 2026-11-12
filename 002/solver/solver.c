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
 *    and keeps energy error bounded over arbitrarily long times).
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
