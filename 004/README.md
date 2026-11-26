# Laboratory Class 004 — The Ising Model I: Physical Derivation, Exact 1D Transfer Matrix & Variational Mean-Field Theory

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class

In Meetings 004 and 005 we investigate one of the most celebrated models in theoretical physics: the **Ising Model of interacting spins on a lattice**. It bridges **classical electrodynamics** (magnetic dipoles in an external magnetic field), **variational principles** (minimizing the Helmholtz free energy functional $F = U - TS$), and **many-body computational physics** (solving systems of $N$ interacting degrees of freedom).

During **Meeting 004 (Part I)**, we focus on the **physical derivation, exact analytical methods (`SymPy`), and variational mean-field analysis (`SciPy` + `Matplotlib`)**:

1. **Derive the Ising Hamiltonian from physical first principles in `SymPy`**:
   * From **electrodynamics and solid-state magnetism**: localized magnetic dipole moments $\boldsymbol{\mu}_i$ interacting via exchange and magnetic dipole-dipole couplings in a crystal with strong uniaxial easy-axis anisotropy and an external magnetic field $\mathbf{B} = B_z\hat{\mathbf{z}}$.
   * From **classical fluid / alloy physics**: the exact mathematical equivalence between a **Grand Canonical Lattice Gas** (site occupation $n_i \in \{0, 1\}$) and an Ising ferromagnet ($s_i \in \{-1, +1\}$).
2. **Solve the 1D Ising Model exactly using the Transfer Matrix method in `SymPy`**:
   * Express the canonical partition function $Z_N = \sum_{\{s_i\}} e^{-\beta\mathcal{H}}$ as the matrix trace $Z_N = \text{Tr}(\mathbf{T}^N) = \lambda_+^N + \lambda_-^N$,
   * Derive exact closed-form formulas for the free energy $f(T, h)$, internal energy $u(T)$, specific heat $c_V(T)$, magnetization $m(T, h)$, susceptibility $\chi(T)$, and correlation length $\xi(T)$, and verify them against brute-force enumeration of all $2^N$ states.
3. **Apply the Variational Principle ($\delta F = 0$) to derive Mean-Field & Landau Theory (`SymPy` + `SciPy`)**:
   * Formulate the Bragg–Williams variational free energy $f_{\text{MF}}(m; T, h)$, derive the self-consistent **Curie–Weiss equation** $m = \tanh(\beta(zJm + h))$, expand $f_{\text{MF}}(m)$ in a Taylor series (`sp.series`) to obtain **Landau's theory of phase transitions**, and solve for the spontaneous magnetization and hysteresis loop using `scipy.optimize.brentq`.

*(In **Meeting 005**, we will solve the full **2D Ising Model** using high-speed **compiled C Monte Carlo libraries** — Metropolis and Wolff cluster algorithms — and compare our simulations with Onsager's exact 2D solution and critical exponents!)*

---

## 2. Files in `004/`

| File | Purpose |
| :--- | :--- |
| [`ising_derivation_and_1d.py`](./ising_derivation_and_1d.py) | Symbolic `SymPy` derivation of the Ising Hamiltonian from (A) magnetic dipoles with uniaxial anisotropy and (B) the lattice gas model; exact solution of the 1D Ising ring via the $2\times 2$ Transfer Matrix; verification against exact $2^N$ state enumeration; and `Matplotlib` plots of $u(T), c_V(T), m(T, h), \xi(T)$. |
| [`mean_field_variational.py`](./mean_field_variational.py) | Variational Bragg–Williams & Landau free energy derivation in `SymPy` ($\partial f_{\text{MF}}/\partial m = 0$, Taylor series expansion, critical exponents $\beta=1/2, \gamma=1$); numerical root-finding via `scipy.optimize.brentq`; and visualization of the double-well free energy landscape, bifurcation diagram, and ferromagnetic hysteresis loop. |

### Running the Scripts

```bash
python3 ising_derivation_and_1d.py
python3 mean_field_variational.py
```

---

## 3. Theoretical Formulation

### A. Physical Origins of the Ising Hamiltonian

#### 1. Localized Magnetic Moments in a Uniaxial Crystal
Consider $N$ magnetic atoms arranged on a regular crystal lattice. Each site $i$ carries a magnetic moment $\boldsymbol{\mu}_i = g\mu_B \mathbf{S}_i$. In an external magnetic field $\mathbf{B} = B_z\hat{\mathbf{z}}$, the total Hamiltonian includes exchange coupling $J_{\text{ex}}$, classical magnetic dipole–dipole interaction $K_{\text{dip}}$ (Lecture 009), uniaxial single-ion crystal anisotropy $D_{\text{anis}}$, and the Zeeman interaction $-\boldsymbol{\mu}_i\cdot\mathbf{B}$:
$$\mathcal{H}_{\text{spin}} = -\sum_{\langle i, j \rangle} \left[J_{\text{ex}}\,\mathbf{S}_i\cdot\mathbf{S}_j + K_{\text{dip}}\left(3S_i^z S_j^z - \mathbf{S}_i\cdot\mathbf{S}_j\right)\right] - D_{\text{anis}}\sum_{i=1}^N (S_i^z)^2 - g\mu_B B_z \sum_{i=1}^N S_i^z.$$
In a crystal with strong easy-axis anisotropy ($D_{\text{anis}} \gg |J_{\text{ex}}|$), energy minimization suppresses the transverse spin components ($S_i^x = S_i^y \approx 0$) and restricts the normalized projection along the easy axis to two discrete orientations, $s_i \equiv S_i^z / S \in \{-1, +1\}$. Since $s_i^2 = 1$, the anisotropy term $-D_{\text{anis}}N S^2$ is a constant shift, leaving the **Ising Hamiltonian** (Lenz 1920, Ising 1925):
$$\mathcal{H}(\{s_i\}) = -J \sum_{\langle i, j \rangle} s_i s_j - h \sum_{i=1}^N s_i, \qquad s_i \in \{-1, +1\},$$
where $\langle i, j \rangle$ denotes nearest-neighbor pairs, $J$ is the effective exchange constant ($J > 0$: **ferromagnet**, $J < 0$: **antiferromagnet**), and $h = \mu B_z$ is the external Zeeman energy.

#### 2. Isomorphism with the Lattice Gas / Binary Alloy
Consider a fluid of particles on a lattice of $N$ sites (each with $z$ nearest neighbors), where $n_i \in \{0, 1\}$ indicates whether site $i$ is empty ($0$) or occupied ($1$). With nearest-neighbor attraction $-\epsilon$ and chemical potential $\mu_{\text{chem}}$:
$$\mathcal{H}_{\text{LG}}(\{n_i\}) = -\epsilon \sum_{\langle i, j \rangle} n_i n_j - \mu_{\text{chem}} \sum_{i=1}^N n_i.$$
Substituting the linear transformation $n_i = \frac{1 + s_i}{2}$ ($s_i \in \{-1, +1\}$) in `SymPy` maps $\mathcal{H}_{\text{LG}}$ directly onto the Ising Hamiltonian up to an additive constant, with:
$$J = \frac{\epsilon}{4}, \qquad h = \frac{\mu_{\text{chem}}}{2} + \frac{z\epsilon}{4}.$$

---

### B. Exact 1D Solution via the Transfer Matrix Method
For a 1D ring of $N$ spins with periodic boundary conditions ($s_{N+1} \equiv s_1$), the canonical partition function at inverse temperature $\beta = \frac{1}{k_B T}$ factorizes into a product of $2\times 2$ matrices:
$$Z_N(T, h) = \sum_{s_1=\pm 1}\cdots\sum_{s_N=\pm 1} \prod_{i=1}^N \exp\left[\beta J s_i s_{i+1} + \frac{\beta h}{2}(s_i + s_{i+1})\right] = \text{Tr}\left(\mathbf{T}^N\right) = \lambda_+^N + \lambda_-^N,$$
where the symmetric **Transfer Matrix** $\mathbf{T}$ and its eigenvalues $\lambda_\pm$ are:
$$\mathbf{T} = \begin{pmatrix} e^{\beta(J + h)} & e^{-\beta J} \\ e^{-\beta J} & e^{\beta(J - h)} \end{pmatrix}, \qquad \lambda_\pm = e^{\beta J}\cosh(\beta h) \pm \sqrt{e^{2\beta J}\sinh^2(\beta h) + e^{-2\beta J}}.$$
In the thermodynamic limit $N \to \infty$, since $\lambda_+ > |\lambda_-|$, the free energy per spin is $f(T, h) = -\lim_{N\to\infty}\frac{k_B T}{N}\ln Z_N = -k_B T \ln\lambda_+$, yielding the exact 1D magnetization:
$$m(T, h) = -\frac{\partial f}{\partial h} = \frac{\sinh(\beta h)}{\sqrt{\sinh^2(\beta h) + e^{-4\beta J}}}.$$
Notice that for $h \to 0$, $m(T, 0) = 0$ for every $T > 0$: **a 1D system with short-range interactions cannot sustain a spontaneous phase transition at finite temperature** because the energy cost $\Delta E = 4J$ of creating a domain wall pair is outweighed by its configurational entropy $T\Delta S \sim k_B T \ln N$!

---

### C. Variational Mean-Field & Landau Theory for $d \ge 2$
In dimensions $d \ge 2$ (coordination number $z = 2d$), replacing the local interaction sum $\sum_{j \in \text{nn}(i)} s_j$ by its thermal average $z m$ yields the variational **Bragg–Williams Helmholtz free energy per spin** $f_{\text{MF}}(m) = u_{\text{MF}}(m) - T s_{\text{MF}}(m)$:
$$f_{\text{MF}}(m; T, h) = -\frac{1}{2}z J m^2 - h m + k_B T \left[\frac{1+m}{2}\ln\left(\frac{1+m}{2}\right) + \frac{1-m}{2}\ln\left(\frac{1-m}{2}\right)\right].$$
Just as mechanical trajectories make the action stationary ($\delta S = 0$, Lectures 001–002), thermodynamic equilibrium makes the Helmholtz free energy stationary ($\frac{\partial f_{\text{MF}}}{\partial m} = 0$, with stability $\frac{\partial^2 f_{\text{MF}}}{\partial m^2} > 0$):
$$\frac{\partial f_{\text{MF}}}{\partial m} = -z J m - h + \frac{k_B T}{2}\ln\left(\frac{1+m}{1-m}\right) = 0 \iff m = \tanh\left(\frac{z J m + h}{k_B T}\right).$$
Expanding $f_{\text{MF}}(m; T, 0)$ in powers of $m$ around $m = 0$ gives **Landau's expansion**:
$$f_{\text{MF}}(m) = -k_B T\ln 2 + \frac{1}{2}k_B\left(T - T_c^{\text{MF}}\right)m^2 + \frac{1}{12}k_B T\,m^4 + \mathcal{O}(m^6), \qquad k_B T_c^{\text{MF}} = z J.$$
For $T < T_c^{\text{MF}}$, the paramagnetic root $m = 0$ becomes an unstable local maximum and splits via a **supercritical pitchfork bifurcation** (identical to the rotating hoop in Meeting 001!) into two symmetric ferromagnetic minima $m_0(T) \approx \pm\sqrt{3(1 - T/T_c^{\text{MF}})} \sim (T_c^{\text{MF}} - T)^\beta$ with critical exponent $\beta_{\text{MF}} = \frac{1}{2}$.

---

## 4. Tasks for Students

### Task 1: Ferromagnetic ($J > 0$) vs. Antiferromagnetic ($J < 0$) 1D Ising Chain
1. Using the symbolic transfer matrix results in [`ising_derivation_and_1d.py`](./ising_derivation_and_1d.py), plot and compare the zero-field magnetic susceptibility $\chi(T, h=0) = \frac{\partial m}{\partial h}\big|_{h=0} = \frac{1}{k_B T}e^{2J/(k_B T)}$ and magnetization curves $m(h)$ at low temperature ($k_B T / |J| = 0.3$) for a **ferromagnet ($J = +1$)** and an **antiferromagnet ($J = -1$)**.
2. Explain physically why $\chi(T) \to \infty$ as $T \to 0$ for $J > 0$, whereas $\chi(T) \to 0$ as $T \to 0$ for $J < 0$ (antiferromagnetic spin locking into alternating $\uparrow\downarrow\uparrow\downarrow$ singlet pairs!).

### Task 2: Exact $4\times 4$ Transfer Matrix for a 2-Leg Ising Spin Ladder
1. Consider a **2-leg Ising ladder** of length $N$ (two coupled parallel 1D chains of spins $\sigma_i = (s_{i,1}, s_{i,2}) \in \{(+1,+1), (+1,-1), (-1,+1), (-1,-1)\}$).
2. Construct the $4\times 4$ transfer matrix $\mathbf{T}_{\sigma, \sigma'}$ in Python/`SciPy`, compute its four eigenvalues $\lambda_1 > \lambda_2 \ge |\lambda_3| \ge |\lambda_4|$ across temperature $T \in [0.3, 4.0]\,J/k_B$ using `scipy.linalg.eigh`, and plot the correlation length $\xi_{\text{ladder}}(T) = \frac{1}{\ln(\lambda_1 / \lambda_2)}$ and specific heat $c_V(T)$ alongside the single 1D chain!

### Task 3: Curie–Weiss Susceptibility ($\gamma = 1$) & Specific Heat Jump ($\Delta c_V$) in Mean-Field Theory
1. Using `SymPy` in [`mean_field_variational.py`](./mean_field_variational.py), differentiate the self-consistent equation $m(T, h) = \tanh\left(\frac{zJm + h}{k_B T}\right)$ implicitly with respect to $h$ at $h = 0$ to derive the **Curie–Weiss susceptibility**:
   $$\chi_{\text{MF}}(T) = \frac{\partial m}{\partial h}\Bigg|_{h=0} = \frac{1 - m_0(T)^2}{k_B T - zJ\big(1 - m_0(T)^2\big)}.$$
2. Verify that for $T > T_c^{\text{MF}}$, $m_0 = 0 \implies \chi_{\text{MF}}(T) = \frac{1}{k_B(T - T_c^{\text{MF}})} \propto (T - T_c^{\text{MF}})^{-\gamma}$ with critical exponent $\gamma = 1$, and plot $\chi_{\text{MF}}^{-1}(T)$ across both $T < T_c^{\text{MF}}$ and $T > T_c^{\text{MF}}$.
3. Compute the mean-field internal energy $u_{\text{MF}}(T) = -\frac{1}{2}zJ m_0(T)^2$ and plot the specific heat $c_V^{\text{MF}}(T) = \frac{du_{\text{MF}}}{dT}$, showing the discontinuous jump $\Delta c_V = \frac{3}{2}k_B$ at $T = T_c^{\text{MF}}$.

### Task 4: Liquid–Gas Phase Coexistence Curve from the Lattice-Gas Isomorphism (Optional / Bonus)
1. Using the lattice-gas mapping $\rho = \langle n_i \rangle = \frac{1 + m}{2}$ from Section 3.A.2, transform your mean-field spontaneous magnetization solution $\pm m_0(T)$ into the **liquid–vapor coexistence curve (binodal)** in the temperature–density $(\rho, T)$ plane: $\rho_{\text{liquid}}(T) = \frac{1 + m_0(T)}{2}$ and $\rho_{\text{gas}}(T) = \frac{1 - m_0(T)}{2}$, with critical point $(\rho_c = \frac{1}{2}, k_B T_c = \frac{z\epsilon}{4})$.
2. Plot the binodal curve $(\rho_{\text{gas}}(T), \rho_{\text{liquid}}(T))$ and the spinodal stability boundary $\rho_{\text{sp}}(T) = \frac{1 \pm \sqrt{1 - T/T_c}}{2}$ in `Matplotlib`.
