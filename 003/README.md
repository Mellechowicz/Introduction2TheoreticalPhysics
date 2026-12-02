# Laboratory Class 003 — Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Syllabus Alignment

In Meeting 003 we apply our full `SymPy` + `SciPy` + compiled `C` (`ctypes`) + `Matplotlib` toolkit to the first two physics problem classes from the course syllabus (`JCMPS.Ii10.14455.26`):

* **Syllabus Lab Topic 1:** *Solving equation of motion of single particle with imposed spatial constrictions.*
* **Syllabus Lab Topic 3:** *Solving equations of motion of many interacting particles.*

To keep the workload focused and manageable within one 2-hour session, you will inspect two working physical simulations and solve **2 focused problems**.

---

## 2. Files in `003/`

| File | Purpose |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symbolic `SymPy` derivation and `scipy.integrate.solve_ivp` simulation (with terminal event detection) for: (1) a particle sliding off a sphere (`simulate_particle_on_sphere(v0=0.0)`), and (2) the Swinging Atwood Machine (Lecture 004, Slide 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Compiled C shared library (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) simulating a 2D ring of $N$ coupled oscillators with arbitrary masses $m_i$ and spring stiffnesses $k_i$. |
| [`animation.py`](./animation.py) | `Vector2D` (`ctypes.Structure`) and `Animation2D` helper class for live `Matplotlib` ring animations. |
| [`particles.py`](./particles.py) | Derives the 2D spring force in `SymPy`, compiles `particles_solver.c`, computes normal-mode frequencies & eigenvectors `(omegas, eigvecs)` via `scipy.linalg.eigh`, and plots trajectories, energy, and dispersion. |

---

## 3. Theoretical Background

### A. Single Particle with Spatial Constraints & Lagrange Multipliers (Lectures 002–004)
For a particle of mass $m$ sliding frictionlessly on a fixed sphere of radius $R$ under gravity $g$ (**Lecture 002 Slide 18 & Lecture 003 Slides 5–6**), imposing $f(r) = r - R = 0$ with Lagrange multiplier $\lambda(t)$ gives:
$$\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.$$
Because the sphere cannot pull the particle inward ($N \ge 0$ is a **unilateral constraint**), the particle detaches at the exact instant $N(\theta^*, \dot{\theta}^*) = 0$ and enters parabolic free fall.

### B. Many Interacting Particles: 2D Ring of $N$ Coupled Oscillators
For $N$ masses $m_i$ connected in a ring by springs $k_i$ of rest length $l_{0,i}$:
$$\mathbf{F}_{i \leftarrow j} = k_{ij}\left(1 - \frac{l_{0,ij}}{\|\mathbf{r}_j - \mathbf{r}_i\|}\right)(\mathbf{r}_j - \mathbf{r}_i).$$
Small circumferential vibrations of a uniform ring ($m_i = m, k_i = k$) obey the acoustic phonon dispersion relation $\omega_n = 2\sqrt{k/m}\,|\sin(q_n/2)|$ with $q_n = 2\pi n/N$, reaching a maximum cutoff frequency $\omega_{\text{cutoff}} = 2\sqrt{k/m}$.

---

## 4. Problems for Students (2 Problems)

### Problem 1: Detachment Angle of a Particle on a Sphere vs. Initial Top Speed $v_0$
1. Using energy conservation $\frac{1}{2}mv_0^2 + mgR = \frac{1}{2}mR^2\dot{\theta}^2 + mgR\cos\theta$ together with $N = mg\cos\theta - mR\dot{\theta}^2 = 0$, verify in `SymPy` that $\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}$ and find the critical speed $v_{0,\text{crit}} = \sqrt{gR}$ above which the particle flies off immediately at $\theta^* = 0^\circ$.
2. Call `simulate_particle_on_sphere(v0=v, verbose=False)` in [`constrained_particle.py`](./constrained_particle.py) for 16 values of $v_0 \in [0, \sqrt{gR}]$ and plot numerical vs. analytical $\theta^*(v_0)$ and floor landing distance $x_{\text{hit}}(v_0)$.

### Problem 2: Single Light-Mass Defect & Localized Vibration Mode in the $N$-Particle Ring
1. Set $N = 16$, uniform `k_bonds = np.full(16, 12.0)`, and `masses = np.ones(16)` except for one light defect `masses[0] = 0.25` in [`particles.py`](./particles.py).
2. Call `omegas, eigvecs = compute_ring_normal_modes(masses, k_bonds)` to identify the localized high-frequency defect mode above $\omega_{\text{cutoff}} = 2\sqrt{12/1} \approx 6.93\text{ rad/s}$ and plot its spatial eigenvector `eigvecs[:, -1]`.
3. Compare the C simulation `integrate_ring_verlet_2d` when only particle `0` is initially displaced radially (`r_init[0] = 1.15 * R0`) for a uniform ring vs. the defect ring.
