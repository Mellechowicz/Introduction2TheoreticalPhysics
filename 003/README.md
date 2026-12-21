# Laboratory Class 003 — Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Syllabus Alignment

In Meeting 003 we apply our `SymPy` + `SciPy` + compiled `C` (`ctypes`) + `Matplotlib` toolkit to two physical problem classes from the course syllabus (`JCMPS.Ii10.14455.26`):

* **Syllabus Lab Topic 1:** *Solving equation of motion of single particle with imposed spatial constrictions.*
* **Syllabus Lab Topic 3:** *Solving equations of motion of many interacting particles.*

> **Why this matters in industry:**
> * **Lagrange multipliers + unilateral contact detachment ($N = 0$)** are the exact mathematical mechanism inside legged/wheeled robotics simulators (`MuJoCo`, `Drake`, `Pinocchio`) to detect foot/wheel liftoff and slip.
> * **Coupled $N$-body spring networks & symplectic C Verlet integration** form the computational backbone of molecular dynamics (`LAMMPS`, `GROMACS`), soft-body physics engines, and structural vibration solvers, where prototyping in Python (`SymPy`/`SciPy`) is paired with compiled C inner loops for speed.

---

## 2. Files in `003/`

| File | Purpose |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symbolic `SymPy` derivation and `scipy.integrate.solve_ivp` simulation (with terminal event detection) for: (1) a particle sliding off a sphere `simulate_particle_on_sphere(v0=0.0)` (Lecture 002 Slide 18 & Lecture 003 Slides 5–6), and (2) the Swinging Atwood Machine (Lecture 004 Slide 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Compiled C shared library (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) simulating a 2D ring of $N$ coupled oscillators with arbitrary masses $m_i$, spring constants $k_i$, and rest lengths $l _ {0,i}$. |
| [`animation.py`](./animation.py) | `Vector2D` (`ctypes.Structure`) and `Animation2D` class for optional live `Matplotlib` animations (`--animate`). |
| [`particles.py`](./particles.py) | Derives & `lambdify`-es the 2D spring force in `SymPy`, compiles `particles_solver.c`, exposes the plain-`NumPy` wrapper `simulate_ring_c(...)`, and plots baseline trajectories, energy, and dispersion. |

---

## 3. Step-by-Step First Run & Sanity Check

Run both starter scripts inside `003/` first to verify compilation and inspect the baseline figures:
```bash
cd 003
python3 constrained_particle.py --no-show
python3 particles.py 12
```
*(Pass `--animate` to `particles.py` if you also want to open a live 2D `FuncAnimation` window of the vibrating ring.)*

| Script | Expected Console Sanity-Check Output | Saved Figure |
| :--- | :--- | :--- |
| `constrained_particle.py` | `theta* = 48.1897 deg (cos(theta*) = 0.666667)` matching analytical `2/3` | `constrained_single_particle.png` |
| `particles.py 12` | `libparticles_solver.so` compiled; `Max relative energy error: ~1e-4` | `coupled_particles_ring.png` |

---

## 4. Theoretical Formulation

### A. Single Particle on a Sphere & Unilateral Detachment (Lecture 002 Slide 18 & Lecture 003 Slides 5–6)
A particle of mass $m$ slides without friction on a fixed sphere of radius $R$ in gravity $g$. Retaining radial coordinate $r$ and imposing the holonomic constraint $f(r) = r - R = 0$ via a Lagrange multiplier $\lambda(t)$:

$$
L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q} _ i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.
$$

Evaluating on the sphere ($r = R, \dot{r} = \ddot{r} = 0$) yields both the angular equation of motion and the normal reaction force $N = \lambda$:

$$
\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.
$$

Because the sphere surface only pushes outward ($N \ge 0$), the particle leaves the sphere at the root $N(\theta(t^{\star}), \dot{\theta}(t^{\star})) = 0$, detected automatically in [`constrained_particle.py`](./constrained_particle.py) via `solve_ivp(..., events=detachment_event)`.

### B. 2D Ring of $N$ Coupled Oscillators (`particles.py` & `particles_solver.c`)
Consider $N$ point masses $m_i$ at 2D positions $\mathbf{r} _ i = (x_i, y_i)$ connected around a closed ring by springs of stiffness $k_i$ and rest length $l _ {0,i}$ (plus radial confinement $k _ {\text{rad}}$ at radius $R_0$):

$$
L = \sum _ {i=0}^{N-1}\frac{1}{2}m_i\left(\dot{x} _ i^2 + \dot{y} _ i^2\right) - \sum _ {i=0}^{N-1}\frac{1}{2}k_i\left(\lVert\mathbf{r} _ {(i+1)\bmod N} - \mathbf{r} _ i\rVert - l _ {0,i}\right)^2 - \sum _ {i=0}^{N-1}\frac{1}{2}k _ {\text{rad}}\left(\lVert\mathbf{r} _ i\rVert - R_0\right)^2.
$$

This directly extends the 1D oscillator from Class `002` to $2N$ coupled degrees of freedom. Using fixed time step $\Delta t$, the compiled C **Velocity Verlet** solver in `particles_solver.c` remains symplectic ($M^T J M = J$ on the $4N$-dimensional phase space), keeping total-energy oscillations bounded at $\mathcal{O}(\Delta t^2)$ with no secular drift while running orders of magnitude faster than an adaptive Python ODE prototype.

---

## 5. Problems for Students (2 Problems)

Both problems directly combine the numerical tools from **Class `001`** (`SymPy` + `sp.lambdify` + `Matplotlib` phase portraits) and **Class `002`** (`scipy.integrate.solve_ivp` prototyping + compiled C `ctypes` acceleration and $\mathcal{O}(\Delta t^2)$ Verlet convergence). Create a new script (e.g. `my_lab003.py` inside `003/`) to solve both problems below.

### Problem 1: Sphere Detachment in Phase Space (`SymPy`/`lambdify` Contours + `solve_ivp` Trajectories)

Suppose the particle at the top of the sphere ($\theta(0) = 0$) is given an initial horizontal push $v_0 = R\dot{\theta}(0) \ge 0$ (take $m = 1.0\text{ kg}, R = 1.0\text{ m}, g = 9.81\text{ m/s}^2$, so $v _ {\text{crit}} = \sqrt{gR} \approx 3.1321\text{ m/s}$).

**Step-by-step instructions:**
1. **Symbolic derivation & `lambdify` (Class `001`):**
   * Define symbols `m, g, R, v0, theta, theta_dot = sp.symbols("m g R v0 theta theta_dot", positive=True)`.
   * Write the constrained mechanical energy and normal reaction force:
     * `H_expr = sp.Rational(1, 2)*m*R**2*theta_dot**2 + m*g*R*sp.cos(theta)`
     * `N_expr = m*g*sp.cos(theta) - m*R*theta_dot**2`
   * Solve `sp.Eq(sp.Rational(1, 2)*m*v0**2 + m*g*R, H_expr)` for `theta_dot**2`, substitute into `sp.Eq(N_expr, 0)`, and solve for `sp.cos(theta)` to prove:

     $$
     \cos\theta^{\star}(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}.
     $$

   * Substitute $m = 1, g = 9.81, R = 1$ and create vectorized NumPy callables `H_fn` and `N_fn` via `sp.lambdify((theta, theta_dot), ..., "numpy")`.
2. **Numerical trajectories (`SciPy` `solve_ivp` from Class `002`):**
   * Import `simulate_particle_on_sphere` from `constrained_particle.py`.
   * Run `res = simulate_particle_on_sphere(v0=eta * np.sqrt(g_val * R_val), verbose=False)` for four dimensionless initial speeds $\eta = v_0 / \sqrt{gR} \in \lbrace 0.0, 0.4, 0.7, 0.9\rbrace$.
   * Recover the angular velocity along the constrained slide directly from $N = mg\cos\theta - mR\dot{\theta}^2$:
     `dth_c = np.sqrt(np.maximum(0.0, (g_val * np.cos(res["th_c"]) - res["N_c"] / m_val) / R_val))`
   * Compare each numerical detachment angle `np.degrees(res["th_detach"])` against the analytical formula $\arccos\big((2 + \eta^2)/3\big)$, and print `res["x_hit"] / R_val`.
3. **Visualization (`Matplotlib`):**
   * Build a 2-panel figure (`problem1_sphere_phase_space.png`):
     * **Left panel (Phase portrait $(\theta, \dot{\theta})$):** Evaluate `H_fn` and `N_fn` on a 2D `np.meshgrid` in **radians** (`TH, DTH = np.meshgrid(np.linspace(0.0, np.pi/2, 200), np.linspace(0.0, 4.0, 200))`) and plot against `np.degrees(TH)`. Draw dashed constant-energy contours $H(\theta, \dot{\theta}) = E(v_0)$ for the four $\eta$ values, the red detachment boundary $N(\theta, \dot{\theta}) = 0$ (shading the forbidden region $N < 0$), and overlay `(np.degrees(res["th_c"]), dth_c)` showing that each `solve_ivp` trajectory stops exactly on $N = 0$.
     * **Right panel (Real space $(x/R, y/R)$):** Draw the sphere arc and overlay all four constrained slides (`res["x_c"], res["y_c"]`) transitioning smoothly into parabolic free flight (`res["x_free"], res["y_free"]`) down to the floor $y = -R$.
4. **Sanity check:** Expected checkpoints $(\eta \to \theta^{\star},\quad x _ {\text{hit}}/R)$: `0.0` $\to$ `48.19 deg, 1.462`; `0.4` $\to$ `43.95 deg, 1.523`; `0.7` $\to$ `33.90 deg, 1.670`; `0.9` $\to$ `20.50 deg, 1.853` (faster initial push causes *earlier* detachment yet *longer* landing range).

---

### Problem 2: $N$-Particle Ring — `SymPy` + `SciPy` Prototype vs. Compiled C Symplectic Verlet

Combine the full `001` $\to$ `002` numerical pipeline on a uniform 2D ring of $N = 8$ coupled oscillators ($R_0 = 2.0$, $k _ {\text{bond}} = 12.0$, $k _ {\text{rad}} = 4.0$, $m_i = 1.0$, $l_0 = 2R_0\sin(\pi / N)$, $t _ {\text{end}} = 20.0\text{ s}$).

**Step-by-step instructions:**
1. **Setup & initial pluck (plain `NumPy`, no `Vector2D` structs):**
   * Import `derive_2d_spring_force_sympy`, `load_particles_library`, and `simulate_ring_c` from `particles.py`.
   * Place $N = 8$ particles at rest on the equilibrium circle, displacing particle `0` radially outward by `15%`, and define the shared time grid `t_eval`:
     ```python
     N, R0, k_bond, k_rad, t_end = 8, 2.0, 12.0, 4.0, 20.0
     l0 = 2.0 * R0 * np.sin(np.pi / N)
     masses = np.ones(N, dtype=np.float64)
     angles = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
     r_init = np.full(N, R0); r_init[0] = 1.15 * R0
     pos0 = np.column_stack([r_init * np.cos(angles), r_init * np.sin(angles)])
     t_eval = np.linspace(0.0, t_end, 4001)  # matches dt = 0.005, n_steps = 4000
     ```
2. **Tier 1 — `SymPy` `lambdify` + `SciPy` `solve_ivp` prototype (Classes `001` + `002`):**
   * Call `spring_force_fn = derive_2d_spring_force_sympy()` to get the `SymPy`-derived 2D spring pair force `(Fx_i, Fy_i)`.
   * Write a concise vectorized RHS for `state = [x_0..x_{N-1}, y_0..y_{N-1}, vx_0..vx_{N-1}, vy_0..vy_{N-1}]` using `np.roll` (note that anchoring the second endpoint at `(0.0, 0.0)` with rest length `R0` reuses `spring_force_fn` directly for the radial tether $-\partial V _ {\text{rad}}/\partial\mathbf{r} _ i$):
     ```python
     def ring_rhs(t, state):
         x, y, vx, vy = state.reshape(4, N)
         fx_b, fy_b = spring_force_fn(x, y, np.roll(x, -1), np.roll(y, -1), k_bond, l0)
         fx_r, fy_r = spring_force_fn(x, y, 0.0, 0.0, k_rad, R0)
         ax = (fx_b - np.roll(fx_b, 1) + fx_r) / masses
         ay = (fy_b - np.roll(fy_b, 1) + fy_r) / masses
         return np.concatenate([vx, vy, ax, ay])
     ```
   * Build `y0 = np.concatenate([pos0[:, 0], pos0[:, 1], np.zeros(2 * N)])`, integrate with `solve_ivp(ring_rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval, rtol=1e-9, atol=1e-11)`, and time it with `time.perf_counter()`.
3. **Tier 2 — Compiled C validation & wall-clock benchmark (Class `002`):**
   * Call `lib = load_particles_library()` and run `t_c, x_c, y_c, T_c, V_c = simulate_ring_c(lib, pos0, dt=0.005, n_steps=4000, masses=masses, k_bond=k_bond, k_rad=k_rad, R0=R0)`, timing the C call with `time.perf_counter()`.
   * Compute the maximum 2D position difference $\max _ {t, i} \lVert\mathbf{r} _ {i,\text{C}}(t) - \mathbf{r} _ {i,\text{SciPy}}(t)\rVert$ and print the C speedup factor (`t_scipy / t_c`).
4. **Symplectic Verlet $\mathcal{O}(\Delta t^2)$ energy-error scaling (extending Class `002` Problem 1 to $16$ DOF):**
   * Loop over four fixed time steps `dt_vals = [0.02, 0.01, 0.005, 0.002]` with `n_steps = int(round(t_end / dt))`, calling `simulate_ring_c(...)` for each and recording $\max _ t |E(t) - E(0)| / E(0)$ where $E = T + V$.
   * Fit the log-log slope with `np.polyfit(np.log10(dt_vals), np.log10(rel_errs), 1)[0]`.
5. **Visualization (`Matplotlib`) & sanity check:**
   * Make a 2-panel figure (`problem2_ring_scipy_vs_c.png`):
     * **Left panel:** Radial displacement $\delta r_0(t) = \sqrt{x_0(t)^2 + y_0(t)^2} - R_0$ comparing `SciPy DOP853` (solid) and compiled C `simulate_ring_c` (dashed), annotating $\max |\Delta \mathbf{r}|$ and the C speedup.
     * **Right panel:** Log-log plot of $\max |\Delta E| / E_0$ vs. $\Delta t$ overlaid with a $\propto \Delta t^2$ reference line.
   * **Sanity check:** At `dt = 0.005`, $\max |\mathbf{r} _ {\text{C}} - \mathbf{r} _ {\text{SciPy}}| \approx 1.2 \times 10^{-4}$ and compiled C runs **100x–600x faster** than `SciPy DOP853`; the Verlet energy errors drop cleanly from $\approx 1.5 \times 10^{-3}$ (`dt = 0.02`) through $\approx 9.2 \times 10^{-5}$ (`dt = 0.005`) to $\approx 1.5 \times 10^{-5}$ (`dt = 0.002`), giving a log-log slope of **$\approx 2.00$**.
