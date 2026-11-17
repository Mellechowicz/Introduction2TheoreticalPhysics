# Laboratorium 002 — Całkowanie numeryczne (`SciPy`) oraz przyspieszanie obliczeń za pomocą skompilowanych bibliotek C (`gcc` + `ctypes`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Na pierwszym spotkaniu wyprowadzaliśmy równania ruchu symbolicznie w bibliotece `SymPy`. Większość nieliniowych układów fizyki teoretycznej (takich jak płaskie wahadło podwójne z **Wykładu 001, Przykład 3** czy chaotyczne układy hamiltonowskie z **Wykładu 003, Slajd 16**) nie posiada rozwiązań analitycznych w postaci zamkniętej i wymaga całkowania numerycznego.

Podczas tych zajęć poznasz **dwupoziomowy warsztat numeryczny**, który będziemy wykorzystywać do końca kursu:

1. **Szybkie prototypowanie w `SciPy` (`scipy.integrate.solve_ivp`)**:
   * Przekształcanie równań wyprowadzonych w `SymPy` w szybką funkcję prawej strony $f(t, \mathbf{y})$ przy użyciu `sympy.lambdify`,
   * Rozwiązywanie zagadnień początkowych adaptacyjnymi metodami Rungego–Kutty (`RK45`, `DOP853`).
2. **Przyspieszanie obliczeń za pomocą skompilowanych bibliotek współdzielonych C (`gcc` + `ctypes`)**:
   * Zrozumienie, dlaczego wywołania zwrotne (callbacks) do Pythona wewnątrz pętli czasowej stanowią wąskie gardło wydajnościowe,
   * Automatyczne generowanie kodu C z lagranżjanu `SymPy` za pomocą klasy `LagrangianToC` (`sympy.physics.mechanics.LagrangesMethod` + `ccode`),
   * Kompilacja plików źródłowych C (`solver.c`) do bibliotek współdzielonych (`libsolver.so`) przy użyciu `gcc -O3 -shared -fPIC` (lub automatycznie za pomocą `CSharedLibraryCompiler`),
   * Bezpośrednie przekazywanie ciągłych tablic `NumPy` do wskaźników w języku C przez `ctypes` (`np.ctypeslib.ndpointer`), co daje **50x–150x przyspieszenie** względem czystego Pythona/SciPy!

---

## 2. Pliki w katalogu `002/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`solver/solver.c`](./solver/solver.c) | Biblioteka C implementująca: (1) integratory oscylatora 1D (jawny Euler, symplektyczny Velocity Verlet oraz RK4) oraz (2) solvery RK4 trajektorii i przekrojów Poincarégo dla płaskiego wahadła podwójnego (2 stopnie swobody). |
| [`ccompiler.py`](./ccompiler.py) | Klasa `CSharedLibraryCompiler` kompilująca pliki `.c` do bibliotek współdzielonych `.so` z poziomu Pythona przy użyciu `gcc -O3 -shared -fPIC -lm`. |
| [`lagrangian_to_c.py`](./lagrangian_to_c.py) | Klasa `LagrangianToC`: przyjmuje dowolny symboliczny lagranżjan `SymPy` $L(\mathbf{q}, \dot{\mathbf{q}})$ i generuje zarówno funkcję kompatybilną z `SciPy`, jak i kompletny, bezalokacyjny solver RK4 w języku C. |
| [`oscillator_integrators.py`](./oscillator_integrators.py) | Kompiluje `solver/solver.c` i porównuje stabilność w przestrzeni fazowej oraz długoczasowe zachowanie energii dla metod: jawny Euler, Velocity Verlet, RK4 w C oraz `scipy.integrate.solve_ivp`. |
| [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py) | Porównuje czas wykonania `scipy.integrate.solve_ivp` ze skompilowaną biblioteką C dla wahadła podwójnego (Wykład 001, Przykład 3) oraz wyznacza regularne i chaotyczne **przekroje Poincarégo** (Wykład 003, Slajd 16). |

---

## 3. Kompilacja i wywoływanie biblioteki współdzielonej C w Pythonie

### Ręczna kompilacja za pomocą `gcc`
Plik [`solver/solver.c`](./solver/solver.c) można skompilować do biblioteki współdzielonej `libsolver.so` jednym poleceniem:
```bash
gcc -O3 -Wall -Wextra -pedantic -shared -fPIC solver/solver.c -o solver/libsolver.so -lm
```
* `-fPIC`: Generuje kod niezależny od położenia (*Position-Independent Code*), wymagany dla bibliotek ładowanych dynamicznie.
* `-shared`: Tworzy bibliotekę współdzieloną (`.so` w systemie Linux) zamiast pliku wykonywalnego.
* `-O3`: Włącza zaawansowaną optymalizację i wektoryzację pętli.
* `-lm`: Dołącza standardową bibliotekę matematyczną języka C (`<math.h>`).

### Automatyczna kompilacja i bezkopiowe przekazywanie tablic `NumPy` przez `ctypes`
Wszystkie skrypty w tym katalogu kompilują `solver.c` automatycznie przy uruchomieniu za pomocą [`ccompiler.py`](./ccompiler.py) i przekazują tablice `NumPy` bezpośrednio przez wskaźnik:
```python
from ctypes import c_double, c_int, cdll
import numpy as np
from ccompiler import CSharedLibraryCompiler

lib_path = CSharedLibraryCompiler("solver/solver.c").compile()
lib = cdll.LoadLibrary(lib_path)

f64_1d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.integrate_verlet_1d.argtypes = [
    c_double, c_double, c_double, c_double, c_double,
    c_double, c_int, f64_1d, f64_1d
]
lib.integrate_verlet_1d.restype = None
```
> **Kluczowa zasada projektowa:** Jeśli zależy Ci na wydajności, nie wywołuj funkcji C wewnątrz pętli `for step in range(N):` w Pythonie! Zamiast tego przekaż bufor wyjściowy `traj_out` do C i wykonaj całą pętlę całkowania po czasie wewnątrz skompilowanej funkcji C (`integrate_rk4`).

### Uruchamianie skryptów
```bash
python3 lagrangian_to_c.py
python3 oscillator_integrators.py
python3 double_pendulum_benchmark.py
```

---

## 4. Zagadnienia fizyczne i numeryczne

### A. Dlaczego jawna metoda Eulera zawodzi dla układów hamiltonowskich?
Dla jednowymiarowego oscylatora harmonicznego ($\ddot{x} = -\omega_0^2 x$) pojedynczy krok **jawnej metody Eulera** ma postać:
$$\begin{pmatrix} x_{n+1} \\ v_{n+1} \end{pmatrix} = \begin{pmatrix} 1 & \Delta t \\ -\omega_0^2 \Delta t & 1 \end{pmatrix} \begin{pmatrix} x_n \\ v_n \end{pmatrix}.$$
Wyznacznik macierzy przejścia wynosi $1 + (\omega_0 \Delta t)^2 > 1$: objętość fazowa rośnie w każdym kroku (łamiąc **twierdzenie Liouville'a**, Wykład 003 Slajd 15), co powoduje wykładniczy wzrost energii całkowitej $E_n = E_0 [1 + (\omega_0 \Delta t)^2]^n$ dla dowolnego $\Delta t > 0$.

Z kolei **algorytm Velocity Verlet**:
$$x_{n+1} = x_n + v_n \Delta t + \frac{1}{2}a(x_n)\Delta t^2, \qquad v_{n+1} = v_n + \frac{1}{2}\big[a(x_n) + a(x_{n+1})\big]\Delta t,$$
jest **integratorem symplektycznym**: jakobian odwzorowania w przestrzeni fazowej wynosi dokładnie $1$, dzięki czemu energia oscyluje wokół wartości dokładnej $E_0$ bez systematycznego dryfu nawet po milionach kroków.

### B. Płaskie wahadło podwójne i przekroje Poincarégo (Wykład 001 Przykład 3 i Wykład 003 Slajd 16)
Dla dwóch mas $m_1, m_2$ na prętach $\ell_1, \ell_2$ o kątach wychylenia $q_1, q_2$ od pionu:
$$L = \frac{1}{2}(m_1 + m_2)\ell_1^2\dot{q}_1^2 + \frac{1}{2}m_2\ell_2^2\dot{q}_2^2 + m_2\ell_1\ell_2\dot{q}_1\dot{q}_2\cos(q_1 - q_2) + (m_1 + m_2)g\ell_1\cos q_1 + m_2 g\ell_2\cos q_2.$$
Układ ma $s = 2$ stopnie swobody (4-wymiarowa przestrzeń fazowa $(q_1, q_2, p_1, p_2)$) i tylko jedną całkę ruchu ($H = E$), więc trajektorie poruszają się po 3-wymiarowej hiperpowierzchni stałej energii. Zgodnie z **Wykładem 003, Slajd 16**, przecinamy tę hiperpowierzchnię **płaszczyzną przekroju Poincarégo** $q_1 = 0$ z warunkiem kierunkowym $\dot{q}_1 > 0$ i rejestrujemy punkty $(q_2, p_2)$:
* Dla niskiej energii ($E = -2.5\,mg\ell$, blisko stanu podstawowego $E_{\min} = -3\,mg\ell$ dla $m_1=m_2=1, \ell_1=\ell_2=1$) punkty układają się na gładkich **krzywych zamkniętych** (ruch quasi-okresowy na niezmienniczych torusach KAM).
* Dla wyższej energii ($E = -1.2\,mg\ell$, dokładnie jak na Wykładzie 003 Slajd 16) torusy ulegają zniszczeniu, a pojedyncza trajektoria wypełnia dwuwymiarowy obszar **rozproszonymi punktami** — jest to sygnatura deterministycznego chaosu hamiltonowskiego.

---

## 5. Zadania do wykonania

### Zadanie 1: Oscylator anharmoniczny (Duffinga) w C oraz SciPy
1. W pliku [`oscillator_integrators.py`](./oscillator_integrators.py) ustaw parametr anharmoniczności $\alpha = 0.5$ w potencjale $V(x) = \frac{1}{2}kx^2 + \frac{1}{4}m\alpha x^4$.
2. Przeprowadź symulację dla trzech różnych kroków czasowych $\Delta t \in \{0.05, 0.01, 0.002\}$ do czasu $t_{\max} = 200\text{ s}$.
3. Wykaż numerycznie, że maksymalny względny błąd energii skaluje się jak $\mathcal{O}(\Delta t^2)$ dla metody Velocity Verlet oraz jak $\mathcal{O}(\Delta t^4)$ dla metody RK4, sporządzając wykres $\max_t |E(t) - E_0|/E_0$ w funkcji $\Delta t$ w skali podwójnie logarytmicznej (`loglog`) w `Matplotlib`.

### Zadanie 2: Automatyczne wygenerowanie solvera C z `SymPy` dla wahadła sprężystego
1. Rozważ płaskie **wahadło sprężyste (elastyczne)** o 2 stopniach swobody: masa $m$ zawieszona na sprężynie o sztywności $k$ i długości swobodnej $\ell_0$, poruszająca się w płaszczyźnie pionowej we współrzędnych uogólnionych $(r(t), \theta(t))$:
   $$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) + mgr\cos\theta - \frac{1}{2}k(r - \ell_0)^2.$$
2. Użyj klasy [`LagrangianToC`](./lagrangian_to_c.py) (`gen.generate_c_solver_source("elastic_pendulum")`), aby automatycznie wygenerować plik `solver/elastic_pendulum.c`, skompiluj go za pomocą [`CSharedLibraryCompiler`](./ccompiler.py) i wywołaj z Pythona przez `ctypes`.
3. Porównaj trajektorię $(x(t), y(t)) = (r\sin\theta, -r\cos\theta)$ z rozwiązaniem `scipy.integrate.solve_ivp` w warunkach **rezonansu parametrycznego 2:1**, w którym częstość drgań sprężyny $\omega_r = \sqrt{k/m}$ jest dwukrotnie większa od częstości wahadła $\omega_\theta = \sqrt{g/\ell_0}$ ($\omega_r = 2\omega_\theta$), obserwując cykliczną wymianę energii między drganiami radialnymi i wahadłowymi!

### Zadanie 3: Wrażliwość na warunki początkowe (efekt motyla) w wahadle podwójnym
1. Korzystając ze skompilowanej funkcji C `double_pendulum_integrate_rk4` w pliku [`double_pendulum_benchmark.py`](./double_pendulum_benchmark.py), zasymuluj dwie trajektorie różniące się początkowym kątem o $\Delta q_1(0) = 10^{-7}\text{ rad}$:
   * Para A w **reżimie regularnym** ($q_1(0) = 0.2, q_2(0) = 0.2, \dot{q}_1(0) = \dot{q}_2(0) = 0$),
   * Para B w **reżimie chaotycznym** ($q_1(0) = 2.0, q_2(0) = 2.0, \dot{q}_1(0) = \dot{q}_2(0) = 0$).
2. Narysuj logarytm odległości w przestrzeni fazowej $\ln\|\mathbf{y}^{(2)}(t) - \mathbf{y}^{(1)}(t)\|$ w funkcji czasu $t$ dla obu par i oszacuj dodatni **maksymalny wykładnik Lapunowa** $\lambda_{\max}$ z nachylenia prostoliniowego odcinka wzrostu w reżimie chaotycznym.

### Zadanie 4: Zrównoleglenie obliczeń przekroju Poincarégo z użyciem OpenMP w C (Opcjonalne / Bonus)
1. Dodaj w pliku `solver/solver.c` funkcję `batch_poincare_omp(...)` wykorzystującą dyrektywę `#pragma omp parallel for`, która oblicza punkty przekroju Poincarégo dla 32 warunków początkowych równolegle na wszystkich rdzeniach procesora.
2. Skompiluj bibliotekę z flagami `flags=["-O3", "-fopenmp"]` w `CSharedLibraryCompiler` i zmierz dodatkowe przyspieszenie wielordzeniowe.
