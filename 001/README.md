# Laboratory Class 001 — Symbolic Mechanics & Phase-Space Visualization (`SymPy` + `Matplotlib`)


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
