# Laboratorium 002 — Całkowanie numeryczne (`SciPy`) oraz przyspieszanie obliczeń za pomocą skompilowanych bibliotek C (`gcc` + `ctypes`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Na pierwszym spotkaniu wyprowadzaliśmy równania ruchu symbolicznie w `SymPy`. Większość nieliniowych układów fizyki teoretycznej (takich jak płaskie wahadło podwójne z **Wykładu 001, Przykład 3** czy chaotyczne układy hamiltonowskie z **Wykładu 003, Slajd 16**) nie posiada rozwiązań w postaci zamkniętej i wymaga całkowania numerycznego.

Podczas tych 2-godzinnych zajęć opanujesz **dwupoziomowy warsztat numeryczny** i rozwiążesz **2 konkretne zadania**:

1. **Szybkie prototypowanie w `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Zamiana równań z `SymPy` na funkcję prawej strony `f(t, y)` przy użyciu `sympy.lambdify`,
   * Całkowanie zagadnień początkowych adaptacyjnymi metodami Rungego–Kutty (`RK45`, `DOP853`).
2. **Przyspieszanie obliczeń za pomocą skompilowanych bibliotek współdzielonych C (`gcc` + `ctypes`)**:
   * Automatyczna kompilacja [`solver/solver.c`](./solver/solver.c) do biblioteki `libsolver.so` (`gcc -O3 -shared -fPIC -lm`),
   * Przekazywanie ciągłych tablic `NumPy` (`float64`) bezpośrednio do wskaźników C przez `ctypes` (`np.ctypeslib.ndpointer`), co daje **50x–150x przyspieszenie** względem czystego Pythona/`SciPy`.

---

## 2. Pliki w katalogu `002/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | Biblioteka C implementująca: (1) integratory oscylatora 1D (`integrate_euler_1d`, `integrate_verlet_1d`, `integrate_rk4_1d`) oraz (2) solvery RK4 trajektorii i przekrojów Poincarégo dla wahadła podwójnego. |
| [`ccompiler.py`](./ccompiler.py) | Klasa `CSharedLibraryCompiler` wywołująca `gcc -O3 -shared -fPIC -lm` z poziomu Pythona i zwracająca ścieżkę do `libsolver.so`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | Klasa `LagrangianToC`: zamienia symboliczny lagranżjan `SymPy` $L(\mathbf{q}, \dot{\mathbf{q}})$ na funkcję dla `SciPy` oraz kod źródłowy C (`ccode`). |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Kompiluje `solver/solver.c`, udostępnia funkcję pomocniczą `simulate_1d_oscillator_c(...)` oraz porównuje metody: jawny Euler, Velocity Verlet, RK4 w C i `solve_ivp`. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Porównuje czas wykonania `SciPy` i skompilowanej biblioteki C (`simulate_double_pendulum_c(...)`) oraz rysuje regularne i chaotyczne **przekroje Poincarégo** (Wykład 003, Slajd 16). |

---

## 3. Zadania dla studentów (2 zadania)

### Zadanie 1: Skalowanie błędu energii metod Velocity Verlet i RK4 dla oscylatora anharmonicznego (Duffinga)
Zbadaj w [`oscillator_integrators.py`](./oscillator_integrators.py), jak maksymalny błąd względny energii zależy od kroku czasowego $\Delta t$ dla potencjału Duffinga $V(x) = \frac{1}{2}kx^2 + \frac{1}{4}m\alpha x^4$:
1. Przyjmij `x0 = 1.0`, `v0 = 0.0`, `k = 1.0`, `m = 1.0`, `alpha = 0.5` ($E_0 = 0.625$) oraz `t_max = 100.0` s.
2. Dla 5 kroków czasowych `dt_list = [0.05, 0.025, 0.01, 0.005, 0.002]` wywołaj `simulate_1d_oscillator_c(...)` dla metod `"verlet"` oraz `"rk4"` i wyznacz `np.max(np.abs(E - E0)) / E0`.
3. Narysuj wykres `plt.loglog` błędu w funkcji `dt` wraz z liniami odniesienia $\propto \Delta t^2$ oraz $\propto \Delta t^4$.

### Zadanie 2: Wrażliwość na warunki początkowe („efekt motyla”) w wahadle podwójnym
Wykorzystaj funkcję `simulate_double_pendulum_c(...)` z pliku [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) do porównania dwóch sąsiednich trajektorii różniących się początkowo o $\delta q_1(0) = 10^{-6}\text{ rad}$ (`dt = 0.002`, `n_steps = 25000`, `t_max = 50.0`):
1. Porównaj **Przypadek A (ruch regularny):** `[0.25, 0.25, 0.0, 0.0]` vs `[0.25 + 1e-6, 0.25, 0.0, 0.0]` oraz **Przypadek B (ruch chaotyczny):** `[2.0, 2.0, 0.0, 0.0]` vs `[2.0 + 1e-6, 2.0, 0.0, 0.0]`.
2. Narysuj rozbieżność kątów $q_1(t)$ oraz wykres `plt.semilogy` odległości $\Delta q(t) = \sqrt{(\Delta q_1)^2 + (\Delta q_2)^2}$ wraz z oszacowaniem wykładnika Lapunowa $\lambda_{\max}$ z nachylenia prostej.
