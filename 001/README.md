# Laboratory Class 001 — Symbolic Mechanics & Phase-Space Visualization (`SymPy` + `Matplotlib`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class

During the first meeting, we focus on **symbolic computation (`SymPy`)** and **scientific visualization (`Matplotlib`)** without worrying about low-level numerical solvers or C compilation yet. Specifically, you will learn how to:

1. Construct the Lagrangian $L(q, \dot{q}, t) = T - V$ directly from Cartesian-to-generalized coordinate transformations $r_a = r_a(q_1, \dots, q_s, t)$ (Lecture 001, Slide 10).
2. Derive the **Euler–Lagrange equations** symbolically:
   $$\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = 0, \qquad i = 1, \dots, s.$$
3. Perform the symbolic **Legendre transformation** to obtain the **Hamiltonian** (Lecture 003, Slides 7–10):
   $$p_i = \frac{\partial L}{\partial \dot{q}_i}, \qquad H(q, p, t) = \sum_{i=1}^s p_i \dot{q}_i - L(q, \dot{q}, t),$$
   and verify conservation laws using **Poisson brackets** $\{f, H\} = \sum_i \left(\frac{\partial f}{\partial q_i}\frac{\partial H}{\partial p_i} - \frac{\partial f}{\partial p_i}\frac{\partial H}{\partial q_i}\right)$.
4. Convert symbolic `SymPy` expressions into fast vectorized `NumPy` functions using `sympy.lambdify`, and plot **effective potentials**, **bifurcation diagrams**, and **phase portraits** in `Matplotlib`.

---

## 2. Files in `001/`

| File | Purpose |
| :--- | :--- |
| [`example_sympy.py`](./example_sympy.py) | Symbolic derivation of the 1D simple pendulum EOM, Legendre transform to $H(\theta, p_\theta)$, small-angle analytical solution via `sympy.dsolve`, and export to LaTeX and C code (`ccode`). |
| [`phase_portraits.py`](./phase_portraits.py) | Uses `SymPy` + `lambdify` + `Matplotlib` to generate: (1) the simple pendulum phase portrait with libration orbits, rotation orbits, and the separatrix $E = mg\ell$ (Lecture 003, Slide 11), and (2) the effective potential $V_{\text{eff}}(\theta)$ and pitchfork bifurcation of a bead on a rotating hoop (Lecture 001, Example 2, Slides 16–17). |
| [`tasks_starter.py`](./tasks_starter.py) | Reusable symbolic operators (`euler_lagrange_equations`, `legendre_transform`, `poisson_bracket`) and starter examples for the Atwood and Swinging Atwood machines (Lecture 004, Slides 11–12). |

### Running the Examples

```bash
python3 example_sympy.py
python3 phase_portraits.py
python3 tasks_starter.py
```

---

## 3. Physical Background from Lectures 001–004

### A. Simple Pendulum Phase Portrait (Lecture 001 Ex. 1 & Lecture 003 Slide 11)
For a mass $m$ on a massless rod of length $\ell$ in a uniform gravitational field $g$:
$$L(\theta, \dot{\theta}) = \frac{1}{2}m\ell^2\dot{\theta}^2 + mg\ell\cos\theta, \qquad p_\theta = \frac{\partial L}{\partial \dot{\theta}} = m\ell^2\dot{\theta}, \qquad H(\theta, p_\theta) = \frac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta = E.$$
In the $(\theta, p_\theta)$ phase space:
* For $-mg\ell < E < mg\ell$, trajectories are **closed curves** corresponding to periodic oscillations (librations).
* For $E > mg\ell$, trajectories are **open curves** corresponding to full rotations.
* The curve $E = +mg\ell$ connecting unstable saddle points at $\theta = \pm\pi, p_\theta = 0$ is the **separatrix** (infinite period $T = \infty$).
* By **Liouville's theorem** (Lecture 003, Slide 15), the phase-space velocity field $\dot{\mathbf{z}} = (\dot{\theta}, \dot{p}_\theta)$ is divergence-free:
  $$\nabla \cdot \dot{\mathbf{z}} = \frac{\partial \dot{\theta}}{\partial \theta} + \frac{\partial \dot{p}_\theta}{\partial p_\theta} = \frac{\partial^2 H}{\partial \theta \partial p_\theta} - \frac{\partial^2 H}{\partial p_\theta \partial \theta} = 0.$$

### B. Bead on a Rotating Hoop (Lecture 001 Ex. 2, Slides 16–17)
A bead of mass $m$ slides frictionlessly on a circular wire hoop of radius $R$ rotating about its vertical diameter with constant angular velocity $\omega$. Starting from 3D Cartesian coordinates:
$$x = R\sin\theta\cos(\omega t), \qquad y = R\sin\theta\sin(\omega t), \qquad z = -R\cos\theta,$$
`SymPy` automatically simplifies $T = \frac{1}{2}m(\dot{x}^2 + \dot{y}^2 + \dot{z}^2)$ and $V = mgz$ to yield:
$$L(\theta, \dot{\theta}) = \frac{1}{2}mR^2\dot{\theta}^2 - V_{\text{eff}}(\theta), \qquad V_{\text{eff}}(\theta) = -mgR\cos\theta - \frac{1}{2}mR^2\omega^2\sin^2\theta.$$
Equilibrium points satisfy $\frac{dV_{\text{eff}}}{d\theta} = mgR\sin\theta\left(1 - \frac{\omega^2 R}{g}\cos\theta\right) = 0$. When $\omega$ exceeds the critical angular velocity $\omega_c = \sqrt{g/R}$, the bottom equilibrium $\theta = 0$ loses stability and bifurcates into two symmetric stable equilibria at $\cos\theta^* = \frac{g}{\omega^2 R} = \left(\frac{\omega_c}{\omega}\right)^2$.

---

## 4. Tasks for Students

Complete the following exercises by extending [`tasks_starter.py`](./tasks_starter.py) (or creating your own script `lab001_solutions.py`):

### Task 1: Atwood & Swinging Atwood Machines (Lecture 004, Slides 11–12)
1. Examine `demo_atwood_and_poisson()` in [`tasks_starter.py`](./tasks_starter.py).
2. For the 1-DOF Atwood machine ($L = \frac{1}{2}(m+M)\dot{x}^2 + (m-M)gx$), use `sympy.dsolve` to find the exact analytical trajectory $x(t)$ for initial conditions $x(0) = x_0, \dot{x}(0) = v_0$, and plot the parabolic phase-space curves $p_x^2 = 2(m+M)[E + (m-M)gx]$ in `Matplotlib` for three different energy levels $E$ and two mass ratios ($m > M$ and $m = M$, where $x$ becomes a cyclic coordinate!).
3. For the 2-DOF Swinging Atwood Machine, verify using `poisson_bracket` that $\{H, H\} = 0$, whereas $\{p_\theta, H\} \neq 0$ (explaining why angular momentum $p_\theta$ is not conserved).

### Task 2: Particle Sliding off a Sphere via Lagrange Multipliers (Lecture 002 Slide 18 & Lecture 003 Slides 5–6)
1. Define the 2-DOF polar Lagrangian $L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m(\dot{r}^2 + r^2\dot{\theta}^2) - mgr\cos\theta$ and the holonomic constraint $f(r) = r - R = 0$.
2. Form the extended Euler–Lagrange equations with the Lagrange multiplier $\lambda$:
   $$\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}, \qquad q_i \in \{r, \theta\}.$$
3. Impose $r(t) = R$ ($\dot{r} = \ddot{r} = 0$) in `SymPy` to express the normal force $N = \lambda(\theta, \dot{\theta})$ and the angular equation of motion $\ddot{\theta}$.
4. Substitute the energy conservation relation $\frac{1}{2}mR^2\dot{\theta}^2 + mgR\cos\theta = mgR$ (starting from rest at $\theta = 0$) into $\lambda(\theta, \dot{\theta})$ using `SymPy`, and solve $\lambda(\theta^*) = 0$ with `sp.solve` to prove symbolically that the particle detaches at $\cos\theta^* = \frac{2}{3}$ ($\theta^* \approx 48.19^\circ$).

### Task 3: Phase Portrait of the Supercritical Rotating Hoop in `Matplotlib`
1. Using the Hamiltonian of the bead on a rotating hoop:
   $$H(\theta, p_\theta) = \frac{p_\theta^2}{2mR^2} + V_{\text{eff}}(\theta) = \frac{p_\theta^2}{2mR^2} - mgR\cos\theta - \frac{1}{2}mR^2\omega^2\sin^2\theta,$$
   write a function in Python using `sp.lambdify` and `Matplotlib` (`contourf`, `contour`, `streamplot`) to plot the $(\theta, p_\theta)$ phase portrait side-by-side for:
   * Subcritical rotation: $\omega / \omega_c = 0.7$,
   * Supercritical rotation: $\omega / \omega_c = 1.5$.
2. On the supercritical plot ($\omega / \omega_c = 1.5$), highlight the **figure-eight homoclinic separatrix** passing through the unstable saddle point at $(\theta = 0, p_\theta = 0)$ ($E_{\text{sep}} = V_{\text{eff}}(0) = -mgR$) and mark the two stable equilibria at $\theta^* = \pm\arccos(1/1.5^2)$.

### Task 4: Analytical vs. Exact Period of the Simple Pendulum (Optional / Bonus)
1. From energy conservation $E = \frac{1}{2}m\ell^2\dot{\theta}^2 - mg\ell\cos\theta = -mg\ell\cos\theta_{\max}$, express the exact oscillation period $T(\theta_{\max})$ as a definite integral:
   $$\frac{T(\theta_{\max})}{T_0} = \frac{\sqrt{2}}{\pi} \int_0^{\theta_{\max}} \frac{d\theta}{\sqrt{\cos\theta - \cos\theta_{\max}}}, \qquad T_0 = 2\pi\sqrt{\frac{\ell}{g}}.$$
2. Use `SymPy` (`sp.series`) to expand the integrand for small amplitudes and derive the first correction $T(\theta_{\max}) / T_0 \approx 1 + \frac{1}{16}\theta_{\max}^2 + \frac{11}{3072}\theta_{\max}^4$.
3. Plot the small-angle approximation ($T/T_0 = 1$), the 2nd- and 4th-order `SymPy` series expansions, and the exact curve across $\theta_{\max} \in (0, \pi)$ in `Matplotlib`.
