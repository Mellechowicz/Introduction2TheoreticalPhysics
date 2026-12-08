# Laboratory Class 005 — Charged Particle in Crossed E and B Fields II: Compiled C Relativistic Boris Pusher, Confinement Breakdown & $\nabla B$ Drift (`gcc` + `ctypes`)

Wersja po polsku dostępna w pliku [`READMEpl.md`](./READMEpl.md).

---

## 1. Goals of the Class & Industrial Motivation

In Meeting 004 we proved symbolically (`SymPy`) and verified in `SciPy` how crossed fields ($\mathbf{E} \perp \mathbf{B}$) split into bounded magnetic $\mathbf{E}\times\mathbf{B}$ drift ($E < cB$) and unbounded electric runaway ($E > cB$, **Lecture 009, Slide 10**).

In real industrial R&D, engineers simulate millions of relativistic steps across wide field scans and spatially non-uniform magnetic channels:
* **Space Propulsion & Fusion (Particle-in-Cell Codes):** Industrial simulators (`WarpX`, `OSIRIS`, Hall-thruster digital twins) never use standard RK4 for long magnetic confinement because non-symplectic RK4 artificially damps cyclotron orbits. Instead, they use a compiled C/C++ **Relativistic Boris Pusher** (1970), which preserves phase-space volume (Liouville's theorem, **Lecture 003 Slide 15**). Boris is *not* symplectic, so a bounded energy error is not guaranteed in arbitrary fields; in the fields of this class (uniform $\mathbf{E}$, $B_z(y)$) its energy error does not drift, and for $\mathbf{E} = 0$ it vanishes up to round-off.
* **High-Voltage Magnetic Insulation & Magnetrons:** Designing magnetron anodes and pulsed-power vacuum transmission lines requires mapping the exact magnetic-insulation breakdown threshold $y_{\max}(E/cB)$ where electrons bridge the electrode gap.
* **Plasma Current Generation ($\mathbf{E}\times\mathbf{B}$ vs. $\nabla B$ Drift):** Understanding why uniform $\mathbf{E}\times\mathbf{B}$ moves ions and electrons together, whereas a magnetic gradient $\nabla B$ separates $+q$ and $-q$ into opposite directions, explains ring currents in Earth's Van Allen radiation belts (satellite electronics shielding) and curved magnetron racetracks.

In **Meeting 005** (`005/`), you will benchmark the compiled C Relativistic Boris library (`60x–140x` faster than `SciPy`) and solve **2 explicit problems**.

---

## 2. Files in `005/`

| File | Purpose |
| :--- | :--- |
| [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c) | Compiled C shared library implementing 3D relativistic `integrate_lorentz_rk4`, time-symmetric volume-preserving `integrate_lorentz_boris`, and ensemble `batch_drift_boris`, supporting magnetic gradient $B_z(y) = B_0(1 + \alpha_{\text{grad}} y)$. |
| [`lorentz_c_benchmark.py`](./lorentz_c_benchmark.py) | Compiles `lorentz_pusher.c` via `../002/ccompiler.py`, exposes the ready-to-use wrapper `simulate_lorentz_c(...)`, benchmarks `SciPy` vs. C `RK4` & `Boris`, and saves `lorentz_boris_benchmark.png`. |

---

## 3. Step-by-Step First Run & C Wrapper Cheat Sheet

### Step 1 — Run the Benchmark Script
```bash
cd 005
python3 lorentz_c_benchmark.py --no-show
```
Expected console sanity check:
* `liblorentz_pusher.so` compiles cleanly with `gcc -O3 -Wall -Wextra -pedantic -shared -fPIC -lm`,
* `Compiled C Relativistic Boris` runs **60x–140x faster** than `SciPy solve_ivp (DOP853)` with `Max position diff < 1e-4`,
* Saves 3-panel plot `lorentz_boris_benchmark.png` showing 3D helical drift, bounded Boris energy vs. drifting RK4 energy at $\Delta t = 0.25$, and 24-particle universal drift.

### Step 2 — Calling the Compiled C Solver in One Line
[`lorentz_c_benchmark.py`](./lorentz_c_benchmark.py) provides `simulate_lorentz_c(...)`, which automatically converts initial 3D velocity `v0` ($|\mathbf{v}_0| < c$) into relativistic momentum $\mathbf{p}_0 = \gamma_0 m\mathbf{v}_0$ and allocates all contiguous `float64` `ctypes` buffers for you:
```python
from lorentz_c_benchmark import load_lorentz_c_library, simulate_lorentz_c

lib = load_lorentz_c_library()
res = simulate_lorentz_c(
    lib,
    r0=[0.0, 0.0, 0.0],
    v0=[0.0, 0.4, 0.0],          # 3D velocity (must satisfy |v0| < c)
    E_vec=[0.0, 0.25, 0.0],
    B_vec=[0.0, 0.0, 1.0],
    dt=0.01,
    n_steps=20000,
    q=1.0, m=1.0, c=1.0,
    grad_B=0.0,                  # B_z(y) = B0 * (1 + grad_B * y)
    method="boris",              # "boris" (volume-preserving) or "rk4"
)
# Returned dictionary keys: res["t"], res["r"] (shape N+1 x 3), res["v"], res["p"], res["gamma"]
```

---

## 4. How the Relativistic Boris Algorithm Preserves Phase-Space Volume

Inside [`solver/lorentz_pusher.c`](./solver/lorentz_pusher.c), `integrate_lorentz_boris` advances $(\mathbf{r}^n, \mathbf{p}^n) \to (\mathbf{r}^{n+1}, \mathbf{p}^{n+1})$ via a time-symmetric Strang splitting:
1. **Half position drift:** $\mathbf{r}^{n+1/2} = \mathbf{r}^n + \frac{\Delta t}{2}\frac{\mathbf{p}^n}{m\gamma(\mathbf{p}^n)}$.
2. **Half electric kick:** $\mathbf{p}^- = \mathbf{p}^n + \frac{q\Delta t}{2}\mathbf{E}$.
3. **Norm-preserving magnetic rotation at $\mathbf{B}(\mathbf{r}^{n+1/2})$:** With $\gamma^- = \sqrt{1 + |\mathbf{p}^-|^2/(mc)^2}$ and $\mathbf{t} = \frac{q\Delta t}{2m\gamma^-}\mathbf{B}$, $\mathbf{s} = \frac{2\mathbf{t}}{1 + |\mathbf{t}|^2}$:
   $$\mathbf{p}' = \mathbf{p}^- + \mathbf{p}^- \times \mathbf{t}, \qquad \mathbf{p}^+ = \mathbf{p}^- + \mathbf{p}' \times \mathbf{s}.$$
   Because this Cayley transform is an **exact orthogonal 3D rotation**, $|\mathbf{p}^+| = |\mathbf{p}^-|$ holds to machine precision for *any* $\Delta t$, preventing artificial magnetic heating or damping! The rotation angle is $2\arctan|\mathbf{t}|$ instead of the exact gyration angle $\Omega\Delta t = 2|\mathbf{t}|$, so the gyration phase lags slightly (error $\propto \Delta t^3$ per step).
4. **Second half electric kick & half position drift:** $\mathbf{p}^{n+1} = \mathbf{p}^+ + \frac{q\Delta t}{2}\mathbf{E}$, followed by $\mathbf{r}^{n+1} = \mathbf{r}^{n+1/2} + \frac{\Delta t}{2}\frac{\mathbf{p}^{n+1}}{m\gamma(\mathbf{p}^{n+1})}$.

---

## 5. Problems for Students (2 Problems)

Work in dimensionless units $m = 1, c = 1, B_0 = 1$. Create `my_lab005.py` inside `005/` to solve the **2 problems** below.

### Problem 1: Magnetic Confinement Breakdown Across the $E_y / (cB_z) = 1$ Threshold

In a magnetron or magnetically insulated diode of anode-cathode gap $d$, electrons emitted from rest at the cathode ($y = 0$) are prevented from reaching the anode ($y = d$) only if their peak cycloid height $y_{\max}$ stays below $d$.

**Step-by-step instructions:**
1. **Quick symbolic formula (`SymPy`):**
   * Recall from Class 004 Problem 2 that for $\eta = E_y / (cB_z) < 1$, boosting to $S'$ ($\beta = \eta$, $\gamma_B = 1/\sqrt{1-\eta^2}$) turns the cycloid from rest into a circle of radius $R' = \frac{\gamma_B^2 m c \eta}{|q| B_z}$, and transverse coordinate $y' = y$ is unchanged by an $x$-boost.
   * Use `SymPy` in 3 lines to simplify $y_{\max}(\eta) = 2R'$ and print the exact analytical formula:
     $$y_{\max}(\eta) = \frac{2mc}{|q|B_z}\frac{\eta}{1 - \eta^2} \qquad (\eta < 1),$$
     which diverges as $\eta \to 1^-$!
2. **Fast parameter scan in compiled C:**
   * Import `load_lorentz_c_library` and `simulate_lorentz_c` from `lorentz_c_benchmark.py`.
   * Scan 28 dimensionless field ratios `eta_vals = np.linspace(0.08, 1.35, 28)` with `r0 = [0, 0, 0]`, `v0 = [0, 0, 0]`, `E_vec = [0, eta, 0]`, `B_vec = [0, 0, 1.0]`, `dt = 0.02`, `n_steps = 12000` ($t_{\max} = 240$, taking `< 40 ms` total in C!).
   * For each `eta`, record:
     * Average $x$-drift velocity `avg_vx = res["r"][-1, 0] / res["t"][-1]`,
     * Maximum transverse excursion `y_max = np.max(res["r"][:, 1])`.
3. **Visualization (`Matplotlib`):** Create a 2-panel figure (`problem1_confinement_breakdown.png`) with vertical dashed line at the light-like threshold $\eta = 1.0$:
   * **Left panel:** Numerical $\langle v_x \rangle / c$ vs. $\eta$ overlaid on the linear drift law $\langle v_x \rangle / c = \eta$ for $\eta < 1$ (showing linear agreement up to $\eta = 1$, followed by bending below $1$ when $\eta > 1$ because $v_y \to c$ steals speed budget under $v_x^2 + v_y^2 < c^2$!).
   * **Right panel:** `plt.semilogy` of numerical $y_{\max}(\eta)$ vs. $\eta$, overlaid on the exact analytical curve $2\eta / (1 - \eta^2)$ for $\eta < 0.98$.
4. **Sanity check:** At $\eta = 0.6$, numerical $y_{\max}$ should match `2 * 0.6 / (1 - 0.36) = 1.8750` to `< 1e-3`!

---

### Problem 2: Charge-Blind $\mathbf{E}\times\mathbf{B}$ Drift vs. Charge-Separating $\nabla B$ Gradient Drift

Compare how a **positive ion/positron** (`q = +1.0, m = 1.0`) and a **negative electron** (`q = -1.0, m = 1.0`) drift in a uniform crossed electric field versus a spatially non-uniform magnetic field $B_z(y) = B_0(1 + \alpha_{\text{grad}} y)$.

**Step-by-step instructions:**
1. Set common launch conditions at the origin `r0 = [0.0, 0.0, 0.0]` with initial velocity purely along $+\hat{\mathbf{y}}$: `v0 = [0.0, 0.40, 0.0]`, `dt = 0.01`, `n_steps = 20000` ($t_{\max} = 200.0$), `B_vec = [0.0, 0.0, 1.0]`.
2. Run **Case A — Pure $\mathbf{E}\times\mathbf{B}$ Drift (`E_vec = [0.0, 0.20, 0.0], grad_B = 0.0`):**
   * Call `simulate_lorentz_c(..., q=+1.0, ...)` and `simulate_lorentz_c(..., q=-1.0, ...)`.
   * Print `avg_vx = res["r"][-1, 0] / res["t"][-1]` for both charges.
   * **Sanity check:** Both $+q$ and $-q$ drift in the **same $+x$ direction** with $\langle v_x \rangle \approx +0.200$ (opposite gyration sense, identical guiding-center translation $\implies$ zero net drift current in a neutral plasma!).
3. Run **Case B — Pure $\nabla B$ Magnetic-Gradient Drift (`E_vec = [0.0, 0.0, 0.0], grad_B = 0.15`):**
   * Call `simulate_lorentz_c(..., q=+1.0, E_vec=[0,0,0], grad_B=0.15)` and `simulate_lorentz_c(..., q=-1.0, E_vec=[0,0,0], grad_B=0.15)`.
   * Print `avg_vx` for both charges and compare its magnitude against the first-order relativistic guiding-center estimate:
     $$|v_{\nabla B}| \approx \frac{1}{2}\gamma_0 v_\perp R_L \frac{|\nabla B|}{B_0} = \frac{\gamma_0 m v_\perp^2 \alpha_{\text{grad}}}{2|q|B_0},$$
     where $v_\perp = 0.40$, $\gamma_0 = 1/\sqrt{1 - 0.40^2} \approx 1.0911$, giving $|v_{\nabla B}| \approx 0.0131$.
   * **Sanity check:** Because initial $v_y(0) > 0$ makes both $+q$ and $-q$ sweep through identical $y$-intervals symmetrically, $+q$ and $-q$ drift with **equal speed in opposite directions** ($x_+(t) = -x_-(t)$, with $\langle v_{x,+} \rangle \approx -0.013$ and $\langle v_{x,-} \rangle \approx +0.013$), separating positive and negative charges!
4. **Visualization (`Matplotlib`):** Create a 2-panel figure (`problem2_ExB_vs_gradB_drift.png`):
   * **Left panel:** $(x(t), y(t))$ trajectories over the first `t <= 45` for $+q$ (blue) and $-q$ (red) in Case A (Pure $\mathbf{E}\times\mathbf{B}$ — co-drifting along $+x$).
   * **Right panel:** $(x(t), y(t))$ trajectories over the full `t <= 200` for $+q$ (blue) and $-q$ (red) in Case B (Pure $\nabla B$ — counter-drifting along $-x$ and $+x$).
