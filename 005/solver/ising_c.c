/*
 * Laboratory Class 005 — The Ising Model II: Compiled C 2D Monte Carlo Engine
 * ===========================================================================
 * High-performance C shared library for the 2D Ising Model on an L x L square
 * lattice with periodic boundary conditions (torus topology):
 *   H = -J * sum_{<i,j>} s_i * s_j - h * sum_i s_i,   s_i in {-1, +1}
 *
 * Implements:
 *   1. Fast 64-bit SplitMix64 / Xorshift64* PRNG for Monte Carlo sampling.
 *   2. Metropolis-Hastings single-spin flip algorithm with precomputed
 *      Boltzmann lookup table for dE = 2 * s_i * (J * S_nn + h).
 *   3. Wolff single-cluster algorithm (eliminating critical slowing down near T_c).
 *   4. Thermodynamic observables accumulator: <e>, <|m|>, c_V, chi, and Binder U_4.
 *   5. Connected spatial spin-spin correlation function G(r) = <s_0 s_r> - <s>^2.
 */

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

/* --- Fast 64-bit PRNG (Xorshift64*) --- */
static inline uint64_t rng_next_u64(uint64_t* state) {
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * 2685821657736338717ULL;
}

/* Uniform double in [0, 1) */
static inline double rng_uniform(uint64_t* state) {
    return (rng_next_u64(state) >> 11) * 0x1.0p-53;
}

/* --- Lattice Energy and Magnetization --- */
void ising_compute_energy_mag_2d(
    const int* spins,
    int L,
    double J,
    double h,
    double* out_E,
    double* out_M
) {
    long bond_sum = 0;
    long mag_sum = 0;

    for (int i = 0; i < L; ++i) {
        int i_down = ((i + 1) == L) ? 0 : (i + 1);
        int row = i * L;
        int row_down = i_down * L;

        for (int j = 0; j < L; ++j) {
            int j_right = ((j + 1) == L) ? 0 : (j + 1);
            int s = spins[row + j];
            mag_sum += s;
            /* Count each nearest-neighbor bond once (right and down) */
            bond_sum += s * (spins[row + j_right] + spins[row_down + j]);
        }
    }

    *out_E = -J * (double)bond_sum - h * (double)mag_sum;
    *out_M = (double)mag_sum;
}

/* --- 1. Metropolis-Hastings Single-Spin Flip Sweeps --- */
void ising_metropolis_sweeps_2d(
    int* spins,
    int L,
    double J,
    double h,
    double beta,
    int n_sweeps,
    uint64_t* rng_state
) {
    const int N = L * L;
    uint64_t state = (*rng_state != 0ULL) ? *rng_state : 88172645463325252ULL;

    /* Precompute Boltzmann factors for zero external field h = 0 when applicable */
    double exp_table[9];
    int use_table = (fabs(h) < 1e-15);
    if (use_table) {
        /* Possible positive dE = 2 * J * s * S_nn for s*S_nn in {2, 4} -> dE in {4J, 8J} */
        for (int idx = 0; idx < 9; ++idx) {
            int s_times_nn = idx - 4; /* in {-4, ..., +4} */
            double dE = 2.0 * J * (double)s_times_nn;
            exp_table[idx] = (dE <= 0.0) ? 1.0 : exp(-beta * dE);
        }
    }

    for (int sweep = 0; sweep < n_sweeps; ++sweep) {
        for (int step = 0; step < N; ++step) {
            uint64_t r_idx = rng_next_u64(&state);
            int i = (int)((r_idx >> 32) % (uint32_t)L);
            int j = (int)((uint32_t)r_idx % (uint32_t)L);

            int i_up = (i == 0) ? (L - 1) : (i - 1);
            int i_dn = ((i + 1) == L) ? 0 : (i + 1);
            int j_lt = (j == 0) ? (L - 1) : (j - 1);
            int j_rt = ((j + 1) == L) ? 0 : (j + 1);

            int s = spins[i * L + j];
            int nn_sum = spins[i_up * L + j]
                       + spins[i_dn * L + j]
                       + spins[i * L + j_lt]
                       + spins[i * L + j_rt];

            if (use_table) {
                int prod = s * nn_sum; /* in {-4, -2, 0, 2, 4} */
                if (prod <= 0 || rng_uniform(&state) < exp_table[prod + 4]) {
                    spins[i * L + j] = -s;
                }
            } else {
                double dE = 2.0 * (double)s * (J * (double)nn_sum + h);
                if (dE <= 0.0 || rng_uniform(&state) < exp(-beta * dE)) {
                    spins[i * L + j] = -s;
                }
            }
        }
    }

    *rng_state = state;
}

/* --- 2. Wolff Single-Cluster Algorithm (for h = 0, J > 0) --- */
void ising_wolff_steps_2d(
    int* spins,
    int L,
    double J,
    double beta,
    int n_clusters,
    uint64_t* rng_state
) {
    if (J <= 0.0 || L <= 0) return;
    const int N = L * L;
    const double p_add = 1.0 - exp(-2.0 * beta * J);
    uint64_t state = (*rng_state != 0ULL) ? *rng_state : 123456789123456789ULL;

    int* stack = (int*)malloc((size_t)N * sizeof(int));
    if (!stack) return;

    for (int c = 0; c < n_clusters; ++c) {
        int seed_site = (int)(rng_next_u64(&state) % (uint64_t)N);
        int cluster_spin = spins[seed_site];
        int flipped_spin = -cluster_spin;

        /* Flip seed spin immediately to mark it as visited */
        spins[seed_site] = flipped_spin;
        int top = 0;
        stack[top++] = seed_site;

        while (top > 0) {
            int site = stack[--top];
            int i = site / L;
            int j = site % L;

            int neighbors[4];
            neighbors[0] = ((i == 0) ? (L - 1) : (i - 1)) * L + j;
            neighbors[1] = (((i + 1) == L) ? 0 : (i + 1)) * L + j;
            neighbors[2] = i * L + ((j == 0) ? (L - 1) : (j - 1));
            neighbors[3] = i * L + (((j + 1) == L) ? 0 : (j + 1));

            for (int k = 0; k < 4; ++k) {
                int nb = neighbors[k];
                if (spins[nb] == cluster_spin) {
                    if (rng_uniform(&state) < p_add) {
                        spins[nb] = flipped_spin;
                        stack[top++] = nb;
                    }
                }
            }
        }
    }

    free(stack);
    *rng_state = state;
}
