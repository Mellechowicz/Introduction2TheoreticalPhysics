# Laboratory Class 003 — Physical Problems I: Constrained Single-Particle Motion & Many Interacting Particles

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals & Syllabus Alignment

This meeting applies the symbolic (`SymPy`), numerical (`SciPy`), compiled-C (`gcc` + `ctypes`), and visualization (`Matplotlib`) tools from Meetings 001–002 to the first two physical problem domains listed in the course syllabus:

* **Syllabus Lab Topic 1:** *Solving equation of motion of a single particle with imposed spatial constrictions.*
* **Syllabus Lab Topic 3:** *Solving equations of motion of many interacting particles.*

---

## 2. Files in `003/`

| File | Purpose |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symbolic derivation (`SymPy`) and numerical solution (`scipy.integrate.solve_ivp` with event detection) for: (1) a particle sliding off a sphere with unilateral constraint $r \ge R$ (Lecture 002 Slide 18 & Lecture 003 Slides 5–6), and (2) the Swinging Atwood Machine (Lecture 004 Slide 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Compiled C library (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) simulating a 2D ring of $N$ interacting particles with arbitrary masses $m_i$, spring stiffnesses $k_i$, and rest lengths $l_{0,i}$. |
| [`animation.py`](./animation.py) | `Vector2D` `ctypes.Structure` and `Animation2D` class for real-time `Matplotlib` animation of the $N$-particle ring. |
| [`particles.py`](./particles.py) | Derives the 2D spring force in `SymPy`, compiles `particles_solver.c`, computes normal-mode eigenfrequencies via `scipy.linalg.eigh`, plots trajectories/energies/dispersion, and launches the live animation. |

### Running the Scripts

```bash
python3 constrained_particle.py
python3 particles.py 12
```
*(You can pass any particle count $N \in [3, 256]$ as a command-line argument to `particles.py`.)*

---

## 3. Theoretical Formulation

### A. Single Particle with Spatial Constraints & Lagrange Multipliers (Lectures 002–004)

#### 1. Particle Sliding off a Sphere (Lecture 002 Slide 18 & Lecture 003 Slides 5–6)
A particle of mass $m$ slides frictionlessly down a fixed sphere of radius $R$ under gravity $g$. Keeping $r$ as a coordinate and imposing the holonomic constraint $f(r) = r - R = 0$ with a Lagrange multiplier $\lambda(t)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.$$
Setting $r = R, \dot{r} = \ddot{r} = 0$ yields the angular equation of motion and the normal reaction force $N = \lambda$:
$$\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.$$
Because the sphere cannot pull the particle inward ($N \ge 0$ is a **unilateral constraint**), the particle detaches from the sphere at the instant $t^*$ when $N(\theta(t^*), \dot{\theta}(t^*)) = 0$. In [`constrained_particle.py`](./constrained_particle.py), we detect this exact moment during numerical integration using `solve_ivp(..., events=detachment_event)` and seamlessly switch to unconstrained 2D projectile motion.

#### 2. Swinging Atwood Machine (Lecture 004, Slide 12)
Two masses $m$ and $M$ are connected by an inextensible string of length $\ell = r + y_M$ over a frictionless pulley. Mass $M$ moves vertically while mass $m$ swings in a vertical plane with polar coordinates $(r, \theta)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}(M + m)\dot{r}^2 + \frac{1}{2}mr^2\dot{\theta}^2 + mgr\cos\theta - Mgr.$$
The Euler–Lagrange equations read:
$$(M + m)\ddot{r} = mr\dot{\theta}^2 + mg\cos\theta - Mg, \qquad \frac{d}{dt}\left(mr^2\dot{\theta}\right) = -mgr\sin\theta.$$
As highlighted on **Lecture 004, Slide 12**, the system is generically chaotic, except at the special mass ratio $M/m = 3$ (Tufillaro, 1986), where an additional conserved quantity exists and trajectories form regular, closed/quasi-periodic loops.

### B. Many Interacting Particles: 2D Ring of $N$ Coupled Oscillators

Consider $N$ material points of masses $m_i$ at 2D positions $\mathbf{r}_i = (x_i, y_i)$ ($i = 0, \dots, N-1$) connected in a closed ring by springs of stiffness $k_i$ and non-zero equilibrium length $l_{0,i}$ (plus an optional radial confining spring $k_{\text{rad}}$ around radius $R_0$):
$$L = \sum_{i=0}^{N-1} \frac{1}{2}m_i \left(\dot{x}_i^2 + \dot{y}_i^2\right) - \sum_{i=0}^{N-1} \frac{1}{2}k_i \left(\|\mathbf{r}_{(i+1)\bmod N} - \mathbf{r}_i\| - l_{0,i}\right)^2 - \sum_{i=0}^{N-1} \frac{1}{2}k_{\text{rad}} \left(\|\mathbf{r}_i\| - R_0\right)^2.$$
From the Euler–Lagrange equations, the force exerted on particle $i$ by neighbor $j = (i \pm 1)\bmod N$ is nonlinear whenever $l_{0,i} > 0$:
$$\mathbf{F}_{i \leftarrow j} = k_{ij}\left(1 - \frac{l_{0,ij}}{\|\mathbf{r}_j - \mathbf{r}_i\|}\right)(\mathbf{r}_j - \mathbf{r}_i).$$
For small circumferential displacements $u_i$ around a uniform ring ($m_i = m, k_i = k$), the linearized equations of motion $\mathbf{M}\ddot{\mathbf{u}} = -\mathbf{K}\mathbf{u}$ yield the famous **acoustic phonon dispersion relation**:
$$\omega_n = 2\sqrt{\frac{k}{m}}\left|\sin\left(\frac{q_n}{2}\right)\right|, \qquad q_n = \frac{2\pi n}{N}, \quad n = 0, 1, \dots, N-1.$$

---

## 4. Tasks for Students

### Task 1: Detachment Angle of a Particle on a Sphere as a Function of Initial Velocity $v_0$
1. Modify `simulate_particle_on_sphere()` in [`constrained_particle.py`](./constrained_particle.py) so the particle starts at the top of the sphere ($\theta(0) = 0$) with a non-zero initial horizontal speed $v_0 = R\dot{\theta}(0) \ge 0$.
2. Using `SymPy`, derive the analytical detachment formula $\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}$ and find the critical speed $v_{0,\max} = \sqrt{gR}$ above which the particle flies off immediately at $\theta^* = 0$.
3. Run `solve_ivp` with `detachment_event` for 20 values of $v_0 / \sqrt{gR} \in [0, 1]$ and plot the numerical detachment angle $\theta^*(v_0)$ and horizontal landing distance $x_{\text{hit}}(v_0)$ against the analytical curve in `Matplotlib`.

### Task 2: Heterogeneous Masses & Impurity Modes in the $N$-Particle Ring (Diatomic Chain)
1. In [`particles.py`](./particles.py), modify the mass array `masses` for $N = 24$ particles in two ways:
   * **Case A (Single Light Impurity):** Set `masses[0] = 0.25` while all other `masses[i] = 1.0`.
   * **Case B (Diatomic Lattice):** Set alternating masses $m_{2j} = 1.0$ and $m_{2j+1} = 2.5$.
2. Compute the eigenfrequencies $\omega_n$ and eigenvectors using `scipy.linalg.eigh(K_mat, M_mat)`:
   * In Case A, identify the **localized high-frequency impurity mode** above the maximum continuum frequency $2\sqrt{k/m}$ and initialize the C simulation `integrate_ring_verlet_2d` with that eigenvector to verify that the vibration remains localized around particle $i = 0$!
   * In Case B, plot the dispersion relation showing the **band gap** between the **acoustic branch** and the **optical branch**.

### Task 3: Swinging Atwood Machine Orbit Classification
1. In [`constrained_particle.py`](./constrained_particle.py), simulate the Swinging Atwood Machine starting from rest ($r(0) = 1, \dot{r}(0) = \dot{\theta}(0) = 0$) for initial angles $\theta_0 \in \{\pi/6, \pi/4, \pi/3, \pi/2\}$ at the integrable mass ratio $M/m = 3$.
2. Plot the resulting $(x(t), y(t))$ orbits and verify energy conservation $E(t) = T(t) + V(t)$ throughout each trajectory.

### Task 4: 3D Spherical Pendulum via Compiled C Solver (Optional / Bonus)
1. A particle of mass $m$ is constrained to move on a sphere of radius $\ell$ ($f(x, y, z) = x^2 + y^2 + z^2 - \ell^2 = 0$) in spherical coordinates $(\theta, \varphi)$:
   $$L(\theta, \varphi, \dot{\theta}, \dot{\varphi}) = \frac{1}{2}m\ell^2\left(\dot{\theta}^2 + \sin^2\theta\,\dot{\varphi}^2\right) + mg\ell\cos\theta.$$
2. Use `LagrangianToC` (from [`../002/lagrangian_to_c.py`](../002/lagrangian_to_c.py)) to generate and compile a C solver for $(\theta(t), \varphi(t))$, verify conservation of azimuthal angular momentum $p_\varphi = m\ell^2\sin^2\theta\,\dot{\varphi}$, and plot the 3D trajectory $(x, y, z)$ on a translucent wireframe sphere in `Matplotlib` (`projection="3d"`).
