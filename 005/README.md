# Laboratory Class 005 — Relativistic Particle in Electromagnetic Fields II: Compiled C Covariant Proper-Time & Boris Pushers (`gcc` + `ctypes`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Computational Motivation

In Meeting `004`, we transformed fields and world-lines in `SciPy` using **coordinate time $t$**, where every observer $S'$ had a different non-uniform timestamp grid $t' _ k = \gamma(t_k - \boldsymbol{\beta}\cdot\mathbf{r} _ k/c)$.

In **Meeting `005`**, we compile a fast shared C library (`solver/lorentz_pusher.c` $\to$ `liblorentz_pusher.so`, **50x–500x faster** than `SciPy`) that solves two major computational challenges in relativistic electrodynamics:
1. **Manifestly Covariant Proper-Time Integration ($d/d\tau$):** Integrating $dx^\mu/d\tau = u^\mu$ and $du^\mu/d\tau = \frac{q}{m} F^\mu{} _ \alpha u^\alpha$ directly in invariant proper time $\tau$ gives **every relativistic observer the exact same grid $\tau_k$** — allowing zero-interpolation 4-vector comparison $\Lambda x_S(\tau_k) = x _ {S'}(\tau_k)$ and smooth integration into extreme $E > cB$ hyperbolic runaway regimes where $t(\tau)$ grows exponentially.
2. **Volume-Preserving Relativistic Boris Pushing (1970):** Used in industrial Particle-in-Cell codes (`WarpX`, `OSIRIS`) for ultra-relativistic beams ($\gamma \gg 1$), Boris preserves phase-space volume (Liouville's theorem, **Lecture 003 Slide 15**) via an exact orthogonal 3D magnetic rotation. Boris is *not* symplectic, so a bounded energy error is not guaranteed in arbitrary fields; in uniform fields its energy error does not drift, and for $\mathbf{E} = \mathbf{0}$ it vanishes up to round-off — completely eliminating RK4's artificial gyroradius damping!

---

## 2. Files in `005/`

| File | Purpose |
| :--- | :--- |
| [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) | Compiled C shared library implementing coordinate-time `integrate_lorentz_rk4` and `integrate_lorentz_boris` (both tracking proper time $\tau$), manifestly covariant `integrate_covariant_tau_rk4` (8D 4-vector state $(x^\mu, u^\mu)$ in proper time $\tau$), and fast C 4-vector booster `boost_worldline_4vec_c`. |
| [`relativistic_observers_c.py`](./relativistic_observers_c.py) | Compiles `lorentz_pusher.c` via `../002/ccompiler.py`, exposes plain-`NumPy` wrappers `simulate_lorentz_c`, `simulate_covariant_tau_c`, and `boost_4vec_trajectory_c`, benchmarks `SciPy` vs. compiled `C`, and saves `relativistic_c_benchmark.png`. |

---

## 3. Step-by-Step First Run & C Wrapper Cheat Sheet

Run the starter benchmark inside `005/` first:
```bash
cd 005
python3 relativistic_observers_c.py --no-show
```
Expected console sanity check:
* `liblorentz_pusher.so` compiles cleanly with `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm`,
* `C Boris (8000 steps)` runs **50x–500x faster** than `SciPy DOP853` with `Max |r_Boris - r_SciPy| ~ 3.5e-5`,
* `4-vector covariance error ~ 3e-12` on the identical proper-time grid and `Mass-shell |u_mu u^mu - c^2| ~ 2e-13`,
* Saves 3-panel plot `relativistic_c_benchmark.png`.

### Plain-`NumPy` C Wrapper Cheat Sheet
```python
from relativistic_observers_c import (
    load_lorentz_c_library,
    simulate_lorentz_c,
    simulate_covariant_tau_c,
    boost_4vec_trajectory_c,
)

lib = load_lorentz_c_library()

# 1. Coordinate-time pusher ("boris" or "rk4") -> keys: t, r, v, p, gamma, tau
res_t = simulate_lorentz_c(lib, r0, v0, E_vec, B_vec, dt=0.01, n_steps=10000, method="boris")

# 2. Manifestly covariant proper-time RK4 -> keys: tau, state8, x4, u4, t, r, v, gamma, u_norm_sq
res_tau = simulate_covariant_tau_c(lib, r0, v0, E_vec, B_vec, dtau=0.005, n_steps=4000)

# 3. Fast C Lorentz boost of all (x^mu, u^mu) snapshots -> shape (n_steps + 1, 8)
boosted_8 = boost_4vec_trajectory_c(lib, res_tau["state8"], beta_vec)
```

---

## 4. Theoretical Formulation: Covariant Proper-Time vs. Boris Splitting

### A. Manifestly Covariant 4-Vector ODE in Proper Time $\tau$
With $\eta _ {\mu\nu} = \mathrm{diag}(+1, -1, -1, -1)$ and mixed field tensor $F^\mu{} _ \alpha = F^{\mu\nu}\eta _ {\nu\alpha}$:

$$
\frac{dx^\mu}{d\tau} = u^\mu, \qquad \frac{du^\mu}{d\tau} = \frac{q}{m} F^\mu{} _ \alpha u^\alpha = \frac{q}{m}\begin{pmatrix} \mathbf{E}\cdot\mathbf{u}/c \cr u^0 \mathbf{E}/c + \mathbf{u}\times\mathbf{B} \end{pmatrix}.
$$

Antisymmetry of $F _ {\mu\nu}$ guarantees $\frac{d}{d\tau}(u _ \mu u^\mu) = 0$, preserving the mass-shell invariant $u _ \mu u^\mu = (u^0)^2 - |\mathbf{u}|^2 = c^2$ and making the proper acceleration magnitude $\alpha(\tau) = \sqrt{-a _ \mu a^\mu} = \sqrt{|\mathbf{a}|^2 - (a^0)^2}$ (where $a^\mu = du^\mu/d\tau$) identical for all observers!

### B. Relativistic Boris Magnetic Rotation
In `integrate_lorentz_boris`, each step splits drift $\to$ half $\mathbf{E}$ kick $\to$ exact 3D magnetic rotation ($\mathbf{p}' = \mathbf{p}^- + \mathbf{p}^-\times\mathbf{t}$, $\mathbf{p}^+ = \mathbf{p}^- + \mathbf{p}'\times\mathbf{s}$ with $\mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B}$, $\mathbf{s} = \frac{2\mathbf{t}}{1+|\mathbf{t}|^2}$) $\to$ half $\mathbf{E}$ kick $\to$ drift. Because $|\mathbf{p}^+| = |\mathbf{p}^-|$ holds to machine precision for any $\Delta t$, pure-magnetic gyration ($\mathbf{E} = \mathbf{0}$) conserves $\gamma$ to machine round-off (with a phase rotation angle $2\arctan|\mathbf{t}|$ instead of $2|\mathbf{t}|$).

---

## 5. Problems for Students (2 Problems)

Work in dimensionless units $q = 1.0, m = 1.0, c = 1.0$. Create `my_lab005.py` inside `005/` to solve both problems below.

### Problem 1: Multi-Observer Boost Sweep on a Shared Proper-Time Grid

Simulate a particle starting from rest ($\mathbf{r} _ 0 = \mathbf{0}, \mathbf{v} _ 0 = \mathbf{0}$) in crossed fields $\mathbf{E} _ S = (0, 0.4, 0)$, $\mathbf{B} _ S = (0, 0, 1.0)$ across **9 relativistic observers** moving along $x$: $\beta_x \in \lbrace -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8\rbrace$.

**Step-by-step instructions:**
1. Import `boost_em_fields`, `boost_velocity` from `../004/field_tensor_and_lorentz_boost.py` (via `sys.path.insert(0, "../004")`) and `load_lorentz_c_library`, `simulate_covariant_tau_c`, `boost_4vec_trajectory_c` from `relativistic_observers_c.py`.
2. Compute the exact invariant proper-time cyclotron period $\tau _ {\text{cyc}} = \frac{2\pi}{\sqrt{B_S^2 - E_S^2}} = \frac{2\pi}{\sqrt{0.84}} \approx 6.855517$, and set an exact submultiple step size so 1 full orbit equals 1000 steps:
   ```python
   E_S, B_S = [0.0, 0.4, 0.0], [0.0, 0.0, 1.0]
   r0, v0 = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
   B_star = np.sqrt(1.0 - 0.4**2)
   tau_cyc = 2.0 * np.pi / B_star
   n_per_orbit = 1000
   dtau = tau_cyc / n_per_orbit
   n_steps = 3 * n_per_orbit
   ```
3. Run `res_S = simulate_covariant_tau_c(lib, r0, v0, E_S, B_S, dtau=dtau, n_steps=n_steps)` once in lab frame $S$.
4. Loop over `beta_vals = [-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.7, 0.8]`. For each `bx`:
   * Boost fields & initial velocity: `E_p, B_p = boost_em_fields(E_S, B_S, [bx, 0, 0])`, `v0_p = boost_velocity(v0, [bx, 0, 0])`.
   * Run directly in $S'$: `res_p = simulate_covariant_tau_c(lib, r0, v0_p, E_p, B_p, dtau=dtau, n_steps=n_steps)`.
   * Boost the lab world-line in C: `boosted_8 = boost_4vec_trajectory_c(lib, res_S["state8"], [bx, 0, 0])`.
   * Record: (a) 4-position covariance error `np.max(np.linalg.norm(boosted_8[:, 0:4] - res_p["x4"], axis=1))`, (b) mass-shell error `np.max(np.abs(res_p["u_norm_sq"] - 1.0))`, (c) coordinate cyclotron period $T'(\beta_x) = t'(\tau _ {\text{cyc}}) - t'(0)$ (`res_p["t"][n_per_orbit]`), and (d) peak Lorentz factor $\gamma' _ {\max}(\beta_x) = \max _ \tau \gamma'(\tau)$.
5. Compare your numerical $T'(\beta_x)$ against the exact relativistic time-dilation formula relative to the drift frame ($\beta_d = 0.4$, $\gamma_d = 1/\sqrt{1-\beta_d^2}$):

   $$
   T' _ {\text{exact}}(\beta_x) = \gamma(\beta_x)\thinspace\gamma_d(1 - \beta_d\beta_x)\thinspace\frac{2\pi}{1 - \beta_d^2}.
   $$

6. **Visualization (`Matplotlib`) & sanity check:** Build a 2-panel figure (`problem1_multi_observer_sweep.png`):
   * **Left panel:** Observer trajectories $(x', y')$ for 5 representative observers $\beta_x \in \lbrace -0.4, 0.0, 0.4, 0.6, 0.8\rbrace$, showing backward-drifting cycloids collapsing into an exact pure circle at $\beta_x = 0.4$ and turning into forward-drifting cycloids for $\beta_x > 0.4$.
   * **Right panel:** Coordinate period $T'(\beta_x)$ (markers vs. analytical curve) and $\gamma' _ {\max}(\beta_x)$ (secondary axis or inset) vs. $\beta_x$, highlighting the global minimum at $\beta_x = 0.4$.
   * **Sanity check:** Across all 9 observers, covariance error `< 1e-11` and mass-shell error `< 1e-12`; at $\beta_x = 0.4$, $T' _ {\min} = 7.4800$ and $\gamma' _ {\max} = 1.0911$, rising to $T' = 12.6501$ ($\gamma' _ {\max} = 2.440$) at $\beta_x = -0.6$ and $T' = 9.2495$ ($\gamma' _ {\max} = 1.667$) at $\beta_x = +0.8$.

---

### Problem 2: Ultra-Relativistic Regimes — High-$\gamma$ Boris vs. RK4 Confinement & Hyperbolic Runaway $t(\tau)$ Dilation

Investigate two extreme relativistic regimes in compiled C:

**Part A — Ultra-Relativistic Magnetic Confinement ($\gamma_0 = 10$):**
1. Set $\mathbf{E} = (0, 0, 0)$, $\mathbf{B} = (0, 0, 1)$, $\gamma_0 = 10.0$, initial velocity `v0_ur = [np.sqrt(1.0 - 1.0/100.0), 0.0, 0.0]` ($|\mathbf{v} _ 0| \approx 0.99499\thinspace c$, Larmor radius $R_L = \gamma_0 v_0 \approx 9.9499$).
2. Integrate for `n_steps = 20000` at coarse step `dt = 2.5` ($t _ {\text{end}} = 50\thinspace 000$, $\approx 796$ full orbits!) with BOTH `method="boris"` and `method="rk4"` via `simulate_lorentz_c`.
3. Compute the relative energy error $|\gamma(t) - \gamma_0| / \gamma_0$ for both pushers and print the maximum error and final $\gamma$.

**Part B — Hyperbolic Runaway ($E > cB$, $\mathbf{E}\cdot\mathbf{B} \neq 0$) Across Two Observers:**
1. Set electric-dominated non-orthogonal fields $\mathbf{E} _ S = (0.0, 0.6, 0.5)$, $\mathbf{B} _ S = (0.0, 0.0, 0.4)$ ($I_1 = -0.45 < 0$, $I_2 = +0.20 \neq 0$), starting from rest at the origin.
2. Integrate with `simulate_covariant_tau_c` up to $\tau _ {\max} = 8.0$ (`dtau = 0.002, n_steps = 4000`) in lab frame $S$ AND in a moving observer frame $S'$ boosted along $z$ at $\boldsymbol{\beta} = (0, 0, 0.8)$ (after boosting $\mathbf{E} _ S, \mathbf{B} _ S, \mathbf{v} _ 0$).
3. Verify 4-position covariance against `boost_4vec_trajectory_c`, and compute the invariant proper-acceleration magnitude $\alpha(\tau) = \sqrt{|\mathbf{a}|^2 - (a^0)^2}$ in BOTH frames using $a^0 = \mathbf{u}\cdot\mathbf{E}$, $\mathbf{a} = u^0\mathbf{E} + \mathbf{u}\times\mathbf{B}$ ($q = m = c = 1$).

**Visualization (`Matplotlib`) & sanity check:**
* Build a 2-panel figure (`problem2_ultrarelativistic_boris_and_tau.png`):
  * **Left panel (Part A):** Semilogy plot of $|\gamma(t) - \gamma_0| / \gamma_0$ over $t \in [0, 50\thinspace 000]$, contrasting C Boris (flat at machine precision `~1e-15`) against C RK4 (drifting steadily to `2.2%` energy loss!).
  * **Right panel (Part B):** Semilogy plot vs. proper time $\tau \in [0, 8]$ showing lab coordinate time $t_S(\tau)$, observer time $t _ {S'}(\tau)$, and Lorentz factors $\gamma_S(\tau), \gamma _ {S'}(\tau)$ exploding exponentially into the hundreds — alongside the invariant proper acceleration $\alpha(\tau)$ matching between $S$ and $S'$!
* **Sanity check:**
  * **Part A:** C Boris keeps `max |dgamma|/gamma0 < 1e-13` ($\gamma _ {\text{final}} = 10.0000$), while C RK4 loses `2.22%` ($\gamma _ {\text{final}} = 9.7777$).
  * **Part B:** At $\tau = 8.0$, $t_S = 259.64$ ($\gamma_S = 188.70$) while $t _ {S'} = 197.09$ ($\gamma _ {S'} = 141.40$); 4-position covariance error `< 1e-11` and $\max|\alpha_S - \alpha _ {S'}| < 10^{-10}$.
