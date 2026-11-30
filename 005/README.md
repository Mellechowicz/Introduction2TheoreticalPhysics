# Laboratory Class 005 — The Ising Model II: 2D Phase Transition, Compiled C Monte Carlo (`Metropolis` & `Wolff`), Onsager's Exact Solution & Critical Phenomena

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class

In Meeting 004 we derived the Ising Hamiltonian from physical systems, solved the 1D chain exactly via the Transfer Matrix (`SymPy`), and analyzed the $d \ge 2$ phase transition using variational Mean-Field Theory (`SciPy`). However, Mean-Field Theory neglects spatial spin fluctuations, predicting $k_B T_c^{\text{MF}}/J = 4$ and critical exponent $\beta_{\text{MF}} = 1/2$ on a 2D square lattice.

During **Meeting 005 (Part II)**, we solve and analyze the **exact 2D Ising Model** using **high-performance compiled C libraries (`gcc -O3 -shared -fPIC` + `ctypes`)** combined with **`SymPy`**, **`SciPy`**, and **`Matplotlib`**:

1. **Derive Onsager's exact 2D critical temperature and spontaneous magnetization in `SymPy`** using Kramers–Wannier self-duality $\sinh\left(\frac{2J}{k_B T_c}\right) = 1 \implies \frac{k_B T_c}{J} = \frac{2}{\ln(1+\sqrt{2})} \approx 2.269185$ and verify the exact critical exponent $\beta = 1/8 = 0.125$.
2. **Compile and benchmark a C Markov Chain Monte Carlo (MCMC) engine (`solver/ising_c.c` $\to$ `libising_c.so`)** implementing both:
   * The **Metropolis–Hastings Single-Spin Flip Algorithm** (with precomputed Boltzmann lookup tables), and
   * The **Wolff Single-Cluster Algorithm** (which flips entire Fortuin–Kasteleyn correlated domains at once to eliminate **critical slowing down** near $T_c$),
   achieving a **$>230\times$ speedup** over pure Python!
3. **Analyze the 2D Phase Transition and Critical Phenomena (`SciPy` + `Matplotlib`)**:
   * Measure internal energy $\langle e \rangle(T)$, spontaneous magnetization $\langle |m| \rangle(T)$, specific heat $c_V(T)$, magnetic susceptibility $\chi(T)$, and the Binder cumulant $U_4(T)$ via the **fluctuation–dissipation theorem**,
   * Visualize 2D spin domain snapshots below, at, and above $T_c$, and extract the correlation length $\xi(T)$ from the spin–spin correlation function $G(r)$ using `scipy.optimize.curve_fit`.

---

## 2. Files in `005/`

| File | Purpose |
| :--- | :--- |
| [`solver/ising_c.c`](./solver/ising_c.c) | Compiled C library (`libising_c.so`) implementing a fast 64-bit Xorshift64* PRNG, Metropolis single-spin sweeps, Wolff cluster updates, thermodynamic observable accumulation ($\langle e \rangle, \langle |m| \rangle, c_V, \chi, U_4$), and the 2D spatial spin–spin correlation function $G(r)$. |
| [`ising_2d_monte_carlo.py`](./ising_2d_monte_carlo.py) | Symbolic `SymPy` analysis of Kramers–Wannier duality and Onsager's formula; Python vs. C Monte Carlo speedup benchmark; 26-temperature phase-transition scan; domain visualization; and correlation-length fitting via `scipy.optimize.curve_fit`. |

### Running the Script

```bash
python3 ising_2d_monte_carlo.py
```

---

## 3. Theoretical & Computational Formulation

### A. Why Compiled C Libraries Are Essential for 2D Lattice Models
On an $L \times L$ square lattice ($N = L^2$ spins), the number of microstates is $2^N$. Even for a modest $L = 32$ ($N = 1024$), $2^{1024} \approx 1.8 \times 10^{308}$ states cannot be enumerated. Instead, we sample configurations $\{s_{i,j}\}$ according to the canonical Boltzmann probability distribution:
$$P(\{s_{i,j}\}) = \frac{1}{Z} e^{-\beta \mathcal{H}(\{s_{i,j}\})}, \qquad \mathcal{H} = -J \sum_{\langle (i,j),(i',j') \rangle} s_{i,j}s_{i',j'} - h \sum_{i,j} s_{i,j}.$$
One **Monte Carlo Sweep (MCS)** performs $N = L^2$ single-spin flip trials. A temperature scan across 26 temperatures with thousands of sweeps per temperature requires nearly $10^8$ local updates — taking several minutes in pure Python, but less than **0.6 seconds** in our compiled C library [`solver/ising_c.c`](./solver/ising_c.c)!

---

### B. Metropolis–Hastings vs. Wolff Cluster Monte Carlo Algorithms

#### 1. Metropolis–Hastings Single-Spin Flip
Selecting a random site $(i, j)$ with spin $s_{i,j} \in \{-1, +1\}$ and nearest-neighbor sum $S_{\text{nn}} = s_{i+1,j} + s_{i-1,j} + s_{i,j+1} + s_{i,j-1} \in \{-4, -2, 0, +2, +4\}$ (with periodic boundary conditions on an $L\times L$ torus), flipping $s_{i,j} \to -s_{i,j}$ changes the energy by:
$$\Delta E = 2 s_{i,j} \left(J S_{\text{nn}} + h\right).$$
To satisfy **detailed balance** $P(\mu) W(\mu \to \nu) = P(\nu) W(\nu \to \mu)$, we accept the flip with probability:
$$W(s_{i,j} \to -s_{i,j}) = \min\left(1, e^{-\beta \Delta E}\right).$$
When $h = 0$, $\Delta E$ takes only 5 discrete values ($\{-8J, -4J, 0, +4J, +8J\}$), allowing `ising_metropolis_sweeps_2d` in [`solver/ising_c.c`](./solver/ising_c.c) to precompute $e^{-\beta\Delta E}$ in a lookup table and avoid calling `exp()` inside the inner loop!

#### 2. Critical Slowing Down & The Wolff Single-Cluster Algorithm
Near the critical temperature $T_c$, spin fluctuations correlate over a diverging correlation length $\xi(T) \sim |T - T_c|^{-\nu}$ ($\nu = 1$ in 2D). Local single-spin flips take a relaxation time $\tau_{\text{int}} \sim \xi^z \sim L^z$ with dynamical exponent $z_{\text{Metropolis}} \approx 2.17$ to decorrelate large domains (**critical slowing down**).

The **Wolff cluster algorithm** (`ising_wolff_steps_2d` in [`solver/ising_c.c`](./solver/ising_c.c)) overcomes this by growing a connected cluster of parallel spins starting from a random seed spin $s_{\text{seed}}$, recursively adding aligned neighbors ($s_{\text{nb}} = s_{\text{seed}}$) with the **Fortuin–Kasteleyn bond probability**:
$$P_{\text{add}} = 1 - e^{-2\beta J},$$
and flipping the entire cluster in a single step ($z_{\text{Wolff}} \approx 0.25$).

---

### C. Onsager's Exact Solution & Fluctuation–Dissipation Observables
By mapping the high-temperature expansion of the 2D square-lattice partition function to its low-temperature dual lattice (**Kramers & Wannier, 1941**), the unique self-dual critical point $K_c = \frac{J}{k_B T_c}$ satisfies:
$$\sinh\left(\frac{2J}{k_B T_c}\right) = 1 \implies \frac{k_B T_c}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.2691853.$$
In 1944, **Lars Onsager** solved the 2D zero-field transfer matrix exactly, and **C. N. Yang (1952)** proved the exact spontaneous magnetization formula for $T < T_c$:
$$m_{\text{Onsager}}(T) = \left[1 - \sinh^{-4}\left(\frac{2J}{k_B T}\right)\right]^{1/8} \propto (T_c - T)^{\beta}, \qquad \beta = \frac{1}{8} = 0.125.$$

In our Monte Carlo simulations, response functions are obtained directly from thermal fluctuations without numerical differentiation (**Fluctuation–Dissipation Theorem**):
* **Specific Heat per Spin:**
  $$\frac{c_V(T)}{k_B} = \beta^2 N \left(\langle e^2 \rangle - \langle e \rangle^2\right) \propto \ln|T - T_c| \quad (\alpha = 0),$$
* **Magnetic Susceptibility:**
  $$\chi(T) = \beta N \left(\langle m^2 \rangle - \langle |m| \rangle^2\right) \propto |T - T_c|^{-\gamma} \quad \left(\gamma = \frac{7}{4} = 1.75\right),$$
* **Binder Fourth-Order Cumulant:**
  $$U_4(L, T) = 1 - \frac{\langle m^4 \rangle}{3\langle m^2 \rangle^2},$$
  which approaches $U_4 \to \frac{2}{3}$ in the ordered ferromagnetic phase ($T \ll T_c$), $U_4 \to 0$ in the Gaussian paramagnetic phase ($T \gg T_c$), and becomes independent of system size $L$ right at the critical point $T = T_c$!

---

## 4. Tasks for Students

### Task 1: Finite-Size Scaling & Pinpointing $T_c$ via the Binder Cumulant $U_4(L, T)$
1. Using `lib.ising_measure_thermodynamics_2d` (which returns the Binder cumulant $U_4$ in `obs[4]`), run temperature scans in the critical window $T \in [2.15, 2.40]\,J/k_B$ for three system sizes $L \in \{16, 32, 48\}$.
2. Plot $U_4(L, T)$ vs. $T$ for all three lattice sizes on the same axes and verify that the three curves intersect at a common point $(T_c, U_4^*)$ matching Onsager's exact critical temperature $T_c \approx 2.269\,J/k_B$!
3. Also plot the peak height of the magnetic susceptibility $\chi_{\max}(L)$ vs. $L$ on a `loglog` scale and verify the finite-size scaling power law $\chi_{\max}(L) \propto L^{\gamma/\nu} = L^{7/4} = L^{1.75}$.

### Task 2: Dynamic Magnetic Hysteresis & Nucleation in the 2D Ising Model
1. Fix the temperature in the ferromagnetic phase at $T = 1.65\,J/k_B < T_c$ on an $L = 48$ lattice.
2. Cycle the external magnetic field $h$ smoothly from $h = +0.6\,J$ down to $h = -0.6\,J$ and back to $+0.6\,J$ in steps of $\Delta h = 0.025\,J$, performing 40 Metropolis sweeps (`lib.ising_metropolis_sweeps_2d`) at each field value and recording the signed magnetization $m(h) = \frac{1}{N}\sum_{i,j} s_{i,j}$.
3. Plot the resulting 2D Monte Carlo hysteresis loop $m(h)$ alongside the Mean-Field hysteresis curve from Lab 004, and explain why the 2D coercive field is smaller than the Mean-Field spinodal prediction (thermal nucleation and growth of droplets of the opposite spin!).

### Task 3: Correlation Length Divergence $\xi(T)$ across the Phase Transition
1. Extend `run_domains_and_correlations()` in [`ising_2d_monte_carlo.py`](./ising_2d_monte_carlo.py) to measure the connected correlation function $G(r)$ and fit the correlation length $\xi(T)$ using `scipy.optimize.curve_fit` across 15 temperatures in $T \in [1.5, 3.5]\,J/k_B$ on an $L = 64$ lattice.
2. Plot $\xi(T)$ vs. $T$ and verify that $\xi(T)$ peaks sharply at $T = T_c$, whereas at $T = T_c$ itself $G(r)$ follows a scale-invariant power-law decay $G(r) \propto r^{-\eta}$ with critical exponent $\eta = 1/4 = 0.25$.

### Task 4: Antiferromagnetic 2D Ising Model & Staggered Magnetization (Optional / Bonus)
1. Set $J = -1.0$ (antiferromagnetic coupling) in `lib.ising_metropolis_sweeps_2d` on an $L = 32$ square lattice at low temperature $T = 1.2\,|J|/k_B$ ($h = 0$).
2. Visualize the resulting spin configuration `spins[i, j]` (observing the checkerboard Néel ground state $s_{i,j} = (-1)^{i+j}$), and define the **staggered magnetization** $m_{\text{stag}} = \frac{1}{N}\left|\sum_{i,j} (-1)^{i+j} s_{i,j}\right|$ to show that on a bipartite square lattice at $h = 0$, the antiferromagnet has the exact same critical temperature $T_c \approx 2.269\,|J|/k_B$ as the ferromagnet!
