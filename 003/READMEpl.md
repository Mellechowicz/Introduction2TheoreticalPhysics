# Laboratorium 003 — Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i zgodność z sylabusem

Na trzecim spotkaniu stosujemy poznany warsztat (`SymPy` + `SciPy` + skompilowane biblioteki `C` przez `ctypes` + `Matplotlib`) do dwóch zagadnień fizycznych z sylabusa (`JCMPS.Ii10.14455.26`):

* **Temat laboratoryjny 1 z sylabusa:** *Rozwiązywanie równania ruchu pojedynczej cząstki z nałożonymi więzami przestrzennymi.*
* **Temat laboratoryjny 3 z sylabusa:** *Rozwiązywanie równań ruchu wielu oddziałujących cząstek.*

Aby zakres pracy był w pełni wykonalny podczas 2 godzin zajęć, przeanalizujesz dwie gotowe symulacje i rozwiążesz **2 konkretne zadania**.

---

## 2. Zadania dla studentów (2 zadania)

### Zadanie 1: Kąt oderwania cząstki od sfery w funkcji prędkości początkowej $v_0$
1. Z zasady zachowania energii $\frac{1}{2}mv_0^2 + mgR = \frac{1}{2}mR^2\dot{\theta}^2 + mgR\cos\theta$ oraz warunku zaniku siły reakcji $N = mg\cos\theta - mR\dot{\theta}^2 = 0$ wyprowadź w `SymPy` wzór $\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}$ i znajdź prędkość krytyczną $v_{0,\text{crit}} = \sqrt{gR}$.
2. Wywołaj `simulate_particle_on_sphere(v0=v, verbose=False)` z pliku [`constrained_particle.py`](./constrained_particle.py) dla 18 wartości $v_0 \in [0, \sqrt{gR}]$ i narysuj kąt oderwania $\theta^*(v_0)$ oraz zasięg upadku $x_{\text{hit}}(v_0)$.

### Zadanie 2: Pojedynczy lekki defekt masy i zlokalizowany mod drgań w pierścieniu $N$ cząstek
1. W oparciu o [`particles.py`](./particles.py) ustaw $N = 16$, `k_bonds = np.full(16, 12.0)` oraz masy `masses = np.ones(16)` z jednym lekkim defektem `masses[0] = 0.25`.
2. Wyznacz częstości i wektory własne `omegas, eigvecs = compute_ring_normal_modes(masses, k_bonds)`, zidentyfikuj zlokalizowany mod powyżej pasma $\omega_{\text{cutoff}} = 2\sqrt{12} \approx 6.93\text{ rad/s}$ i porównaj w bibliotece C `integrate_ring_verlet_2d` drgania po początkowym wychyleniu wyłącznie cząstki `0` dla pierścienia jednorodnego i pierścienia z defektem.
