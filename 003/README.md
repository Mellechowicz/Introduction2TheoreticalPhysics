# Laboratory Class 003 — Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Syllabus Alignment

In Meeting 003 we apply our `SymPy` + `SciPy` + compiled `C` (`ctypes`) + `Matplotlib` toolkit to two physical problem classes from the course syllabus (`JCMPS.Ii10.14455.26`):

* **Syllabus Lab Topic 1:** *Solving equation of motion of single particle with imposed spatial constrictions.*
* **Syllabus Lab Topic 3:** *Solving equations of motion of many interacting particles.*

> **Why this matters in industry:**
> * **Lagrange multipliers + unilateral contact detachment ($N = 0$)** are the exact mathematical mechanism inside legged/wheeled robotics simulators (`MuJoCo`, `Drake`, `Pinocchio`) to detect foot/wheel liftoff and slip.
> * **Defect modes in coupled oscillator lattices** explain how localized vibrational and photonic modes trap energy around crystal impurities in semiconductor sensors, MEMS resonators, and acoustic metamaterials.

---

## 2. Files in `003/`

| File | Purpose |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symbolic `SymPy` derivation and `scipy.integrate.solve_ivp` simulation (with terminal event detection) for: (1) a particle sliding off a sphere `simulate_particle_on_sphere(v0=0.0)` (Lecture 002 Slide 18 & Lecture 003 Slides 5–6), and (2) the Swinging Atwood Machine (Lecture 004 Slide 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Compiled C shared library (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) simulating a 2D ring of $N$ coupled oscillators with arbitrary masses $m_i$, spring constants $k_i$, and rest lengths $l_{0,i}$. |
| [`animation.py`](./animation.py) | `Vector2D` (`ctypes.Structure`) and `Animation2D` class for live `Matplotlib` animations of the $N$-particle ring. |
| [`particles.py`](./particles.py) | Derives the 2D spring force in `SymPy`, compiles `particles_solver.c`, computes normal-mode frequencies & eigenvectors `(omegas, eigvecs)` via `scipy.linalg.eigh`, and plots trajectories, energy, and dispersion. |

---

## 3. Step-by-Step First Run & Sanity Check

Run both starter scripts inside `003/` first to verify compilation and inspect the baseline figures:
```bash
cd 003
python3 constrained_particle.py --no-show
python3 particles.py 12 --no-show
```
*(Without `--no-show`, `particles.py` also opens a live 2D `FuncAnimation` window of the vibrating ring.)*

| Script | Expected Console Sanity-Check Output | Saved Figure |
| :--- | :--- | :--- |
| `constrained_particle.py` | `theta* = 48.1897 deg (cos(theta*) = 0.666667)` matching analytical `2/3` | `constrained_single_particle.png` |
| `particles.py 12` | `libparticles_solver.so` compiled; `Max relative energy error: ~1e-4` | `coupled_particles_ring.png` |

---

## 4. Theoretical Formulation

### A. Single Particle on a Sphere & Unilateral Detachment (Lecture 002 Slide 18 & Lecture 003 Slides 5–6)
A particle of mass $m$ slides without friction on a fixed sphere of radius $R$ in gravity $g$. Retaining radial coordinate $r$ and imposing the holonomic constraint $f(r) = r - R = 0$ via a Lagrange multiplier $\lambda(t)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.$$
Evaluating on the sphere ($r = R, \dot{r} = \ddot{r} = 0$) yields both the angular equation of motion and the normal reaction force $N = \lambda$:
$$\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.$$
Because the sphere surface only pushes outward ($N \ge 0$), the particle leaves the sphere at the root $N(\theta(t^*), \dot{\theta}(t^*)) = 0$, detected automatically in [`constrained_particle.py`](./constrained_particle.py) via `solve_ivp(..., events=detachment_event)`.

### B. 2D Ring of $N$ Coupled Oscillators (`particles.py` & `particles_solver.c`)
Consider $N$ point masses $m_i$ at 2D positions $\mathbf{r}_i = (x_i, y_i)$ connected around a closed ring by springs of stiffness $k_i$ and rest length $l_{0,i}$ (plus radial confinement $k_{\text{rad}}$ at radius $R_0$):
$$L = \sum_{i=0}^{N-1}\frac{1}{2}m_i\left(\dot{x}_i^2 + \dot{y}_i^2\right) - \sum_{i=0}^{N-1}\frac{1}{2}k_i\left(\|\mathbf{r}_{(i+1)\bmod N} - \mathbf{r}_i\| - l_{0,i}\right)^2 - \sum_{i=0}^{N-1}\frac{1}{2}k_{\text{rad}}\left(\|\mathbf{r}_i\| - R_0\right)^2.$$
For small tangential oscillations of a **uniform** ring ($m_i = m, k_i = k$), solving $\mathbf{K}\mathbf{u} = \omega^2 \mathbf{M}\mathbf{u}$ gives the acoustic phonon dispersion band:
$$\omega_n = 2\sqrt{\frac{k}{m}}\left|\sin\left(\frac{q_n}{2}\right)\right| \le \omega_{\text{cutoff}} = 2\sqrt{\frac{k}{m}}, \qquad q_n = \frac{2\pi n}{N}.$$

---

## 5. Problems for Students (2 Problems)

Create a new script (e.g. `my_lab003.py` inside `003/`) or extend the starter scripts to solve the **2 problems** below.

### Problem 1: Sphere Detachment Angle & Landing Distance vs. Initial Push $v_0$

Suppose the particle at the top of the sphere ($\theta(0) = 0$) is given an initial horizontal push $v_0 = R\dot{\theta}(0) \ge 0$.

**Step-by-step instructions:**
1. **Symbolic derivation (`SymPy`):**
   * Define symbols `m, g, R, v0, theta, theta_dot = sp.symbols("m g R v0 theta theta_dot", positive=True)`.
   * Write the energy conservation equation between the top ($\theta = 0, R\dot{\theta} = v_0$) and angle $\theta$:
     `eq_energy = sp.Eq(sp.Rational(1, 2)*m*v0**2 + m*g*R, sp.Rational(1, 2)*m*R**2*theta_dot**2 + m*g*R*sp.cos(theta))`
   * Solve `eq_energy` for `theta_dot**2`, substitute into the zero-normal-force condition $N = mg\cos\theta - mR\dot{\theta}^2 = 0$, and solve for `sp.cos(theta)` to prove:
     $$\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}.$$
   * Print the critical speed $v_{0,\text{crit}} = \sqrt{gR}$ (`3.1321 m/s` for $R = 1.0\text{ m}, g = 9.81\text{ m/s}^2$) at which $\cos\theta^* = 1$ ($\theta^* = 0^\circ$, immediate liftoff!).
2. **Numerical scan (`SciPy`):**
   * Import `simulate_particle_on_sphere` from `constrained_particle.py`.
   * Create 18 initial speeds `v0_vals = np.linspace(0.0, np.sqrt(9.81 * 1.0), 18)`.
   * For each `v` in `v0_vals`, call `res = simulate_particle_on_sphere(v0=float(v), verbose=False)` and collect `res["th_detach"]` (converted to degrees via `np.degrees`) and `res["x_hit"]` (horizontal landing coordinate on the floor $y = -R$).
3. **Visualization (`Matplotlib`):**
   * Make a 2-panel figure (`problem1_sphere_detachment_v0.png`) with dimensionless speed $\eta = v_0 / \sqrt{gR} \in [0, 1]$ on the horizontal axis:
     * **Left panel:** Numerical detachment angle $\theta^*(\eta)$ [deg] (markers) overlaid on the exact analytical curve $\arccos\!\big(\min(1, (2 + \eta^2)/3)\big)$ (solid line).
     * **Right panel:** Floor landing distance $x_{\text{hit}}(\eta) / R$ vs. $\eta$.
4. **Sanity check:** At $\eta = 0$, $\theta^* \approx 48.19^\circ$ and $x_{\text{hit}} / R \approx 1.462$; at $\eta = 1$ ($v_0 = \sqrt{gR}$), $\theta^* = 0^\circ$ and free fall starts directly from $(0, +R)$ with horizontal range $x_{\text{hit}} / R = v_{0,\text{crit}}\sqrt{4R/g} / R = 2.000$!

---

### Problem 2: Single Light-Mass Defect & Localized Vibration Mode in the Coupled Ring

Investigate what happens to a ring of $N = 16$ coupled particles when **one single particle (`i = 0`) is 4x lighter** than its neighbors (`masses[0] = 0.25`, all other `masses[1:] = 1.0`).

**Step-by-step instructions:**
1. Import `load_particles_library`, `compute_ring_normal_modes`, and `Vector2D` from `particles.py`.
2. Set `N = 16`, `R0 = 2.0`, `k_rad = 4.0`, `dt = 0.005`, `n_steps = 4000`, `chord_l0 = 2.0 * R0 * np.sin(np.pi / N)`, `k_bonds = np.full(N, 12.0)`, `l0_bonds = np.full(N, chord_l0)`.
3. Build two mass arrays:
   * `masses_uniform = np.ones(N, dtype=np.float64)`
   * `masses_defect = np.ones(N, dtype=np.float64); masses_defect[0] = 0.25`
4. **Eigenmode analysis (`scipy.linalg.eigh`):**
   * Call `omegas_u, vecs_u = compute_ring_normal_modes(masses_uniform, k_bonds)` and `omegas_d, vecs_d = compute_ring_normal_modes(masses_defect, k_bonds)`.
   * Print `omegas_u[-1]` and `omegas_d[-1]`.
   * **Sanity check:** The uniform ring never exceeds the phonon band cutoff $\omega_{\text{cutoff}} = 2\sqrt{12/1} \approx 6.928\text{ rad/s}$, whereas the light defect splits off an **isolated high-frequency mode** at $\omega_{\max} \approx 10.47\text{ rad/s}$ well above the band!
5. **Time-domain C simulation (`integrate_ring_verlet_2d`):**
   * Initialize all $N = 16$ particles at rest on the equilibrium circle `angles = np.linspace(0, 2*np.pi, N, endpoint=False)`, **except** displace particle `0` radially outward by `15%` (`r_init = np.full(N, R0); r_init[0] = 1.15 * R0`).
   * Run `lib.integrate_ring_verlet_2d(...)` twice: once with `masses_uniform` and once with `masses_defect`.
   * From `traj_x, traj_y`, compute particle `0`'s radial displacement $\delta r_0(t) = \sqrt{x_0(t)^2 + y_0(t)^2} - R_0$.
6. **Visualization (`Matplotlib`):**
   * Make a 2-panel figure (`problem2_ring_defect_mode.png`):
     * **Left panel:** Bar or stem plot of the spatial eigenvector `vecs_d[:, -1]` vs. particle index $i \in \{0, \dots, 15\}$, showing strong localization on site $i = 0$ and its nearest neighbors $i = 1, 15$.
     * **Right panel:** Time series $\delta r_0(t)$ over $t \in [0, 20]\text{ s}$ comparing the uniform ring (initial pluck quickly disperses around the ring) vs. the light-defect ring (high-frequency vibration stays trapped at site `0`!).
