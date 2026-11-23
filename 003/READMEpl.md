# Laboratorium 003 — Problemy fizyczne I: Ruch pojedynczej cząstki z więzami oraz układy wielu oddziałujących cząstek

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i zgodność z sylabusem

Na trzecim spotkaniu wykorzystujemy poznane na zajęciach 001–002 narzędzia symboliczne (`SymPy`), numeryczne (`SciPy`), skompilowane biblioteki C (`gcc` + `ctypes`) oraz wizualizację (`Matplotlib`) do rozwiązania dwóch pierwszych grup problemów fizycznych określonych w sylabusie przedmiotu:

* **Temat laboratoryjny 1 z sylabusa:** *Rozwiązywanie równania ruchu pojedynczej cząstki z nałożonymi więzami przestrzennymi.*
* **Temat laboratoryjny 3 z sylabusa:** *Rozwiązywanie równań ruchu wielu oddziałujących cząstek.*

---

## 2. Pliki w katalogu `003/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`constrained_particle.py`](./constrained_particle.py) | Symboliczne wyprowadzenie (`SymPy`) oraz numeryczne rozwiązanie (`scipy.integrate.solve_ivp` z detekcją zdarzeń) dla: (1) cząstki zsuwającej się ze sfery z więzami jednostronnymi $r \ge R$ (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6) oraz (2) wahadłowej maszyny Atwooda (Wykład 004 Slajd 12). |
| [`solver/particles_solver.c`](./solver/particles_solver.c) | Skompilowana biblioteka C (`Vector2D`, `step_verlet_2d`, `integrate_ring_verlet_2d`) symulująca dwuwymiarowy pierścień $N$ oddziałujących cząstek o dowolnych masach $m_i$, stałych sprężystości $k_i$ oraz długościach spoczynkowych $l_{0,i}$. |
| [`animation.py`](./animation.py) | Struktura `Vector2D` (`ctypes.Structure`) oraz klasa `Animation2D` do animacji w czasie rzeczywistym pierścienia $N$ cząstek w `Matplotlib`. |
| [`particles.py`](./particles.py) | Wyprowadza siłę sprężystą 2D w `SymPy`, kompiluje `particles_solver.c`, wyznacza częstości modów normalnych za pomocą `scipy.linalg.eigh`, rysuje trajektorie/energię/relację dyspersji oraz uruchamia animację. |

### Uruchamianie skryptów

```bash
python3 constrained_particle.py
python3 particles.py 12
```
*(Możesz przekazać dowolną liczbę cząstek $N \in [3, 256]$ jako argument wiersza poleceń do skryptu `particles.py`.)*

---

## 3. Sformułowanie teoretyczne

### A. Pojedyncza cząstka z więzami przestrzennymi i mnożniki Lagrange'a (Wykłady 002–004)

#### 1. Cząstka zsuwająca się ze sfery (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6)
Cząstka o masie $m$ zsuwa się bez tarcia po nieruchomej sferze o promieniu $R$ w polu grawitacyjnym $g$. Zachowując współrzędną radialną $r$ i nakładając więz holonomiczny $f(r) = r - R = 0$ z mnożnikiem Lagrange'a $\lambda(t)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m\left(\dot{r}^2 + r^2\dot{\theta}^2\right) - mgr\cos\theta, \qquad \frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}.$$
Podstawienie warunku ruchu po sferze $r = R, \dot{r} = \ddot{r} = 0$ daje równanie ruchu kątowego oraz siłę reakcji normalnej podłoża $N = \lambda$:
$$\ddot{\theta} = \frac{g}{R}\sin\theta, \qquad N(\theta, \dot{\theta}) = \lambda = mg\cos\theta - mR\dot{\theta}^2.$$
Ponieważ sfera nie może przyciągać cząstki do wewnątrz ($N \ge 0$ stanowi **więz jednostronny**), cząstka odrywa się od powierzchni sfery dokładnie w chwili $t^*$, w której $N(\theta(t^*), \dot{\theta}(t^*)) = 0$. W skrypcie [`constrained_particle.py`](./constrained_particle.py) wykrywamy ten moment podczas całkowania numerycznego za pomocą `solve_ivp(..., events=detachment_event)` i płynnie przechodzimy do rzutu ukośnego w polu grawitacyjnym.

#### 2. Wahadłowa maszyna Atwooda (Wykład 004, Slajd 12)
Dwie masy $m$ oraz $M$ są połączone nierozciągliwą nicią o długości $\ell = r + y_M$ przerzuconą przez bloczek bez tarcia. Masa $M$ porusza się pionowo, natomiast masa $m$ waha się w płaszczyźnie pionowej we współrzędnych biegunowych $(r, \theta)$:
$$L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}(M + m)\dot{r}^2 + \frac{1}{2}mr^2\dot{\theta}^2 + mgr\cos\theta - Mgr.$$
Równania Eulera–Lagrange'a mają postać:
$$(M + m)\ddot{r} = mr\dot{\theta}^2 + mg\cos\theta - Mg, \qquad \frac{d}{dt}\left(mr^2\dot{\theta}\right) = -mgr\sin\theta.$$
Jak podkreślono na **Wykładzie 004, Slajd 12**, układ ten jest w ogólności chaotyczny, z wyjątkiem szczególnego stosunku mas $M/m = 3$ (Tufillaro, 1986), dla którego pojawia się dodatkowa całka ruchu, a orbity są regularne.

### B. Wiele oddziałujących cząstek: Pierścień $N$ sprzężonych oscylatorów 2D

Rozważmy $N$ punktów materialnych o masach $m_i$ i położeniach na płaszczyźnie $\mathbf{r}_i = (x_i, y_i)$ ($i = 0, \dots, N-1$), połączonych w zamknięty pierścień sprężynami o sztywnościach $k_i$ i niezerowych długościach swobodnych $l_{0,i}$ (oraz opcjonalną radialną sprężyną stabilizującą $k_{\text{rad}}$ wokół promienia $R_0$):
$$L = \sum_{i=0}^{N-1} \frac{1}{2}m_i \left(\dot{x}_i^2 + \dot{y}_i^2\right) - \sum_{i=0}^{N-1} \frac{1}{2}k_i \left(\|\mathbf{r}_{(i+1)\bmod N} - \mathbf{r}_i\| - l_{0,i}\right)^2 - \sum_{i=0}^{N-1} \frac{1}{2}k_{\text{rad}} \left(\|\mathbf{r}_i\| - R_0\right)^2.$$
Z równań Eulera–Lagrange'a wynika, że siła działająca na cząstkę $i$ ze strony sąsiada $j = (i \pm 1)\bmod N$ jest nieliniowa dla $l_{0,i} > 0$:
$$\mathbf{F}_{i \leftarrow j} = k_{ij}\left(1 - \frac{l_{0,ij}}{\|\mathbf{r}_j - \mathbf{r}_i\|}\right)(\mathbf{r}_j - \mathbf{r}_i).$$
Dla małych wychyleń obwodowych $u_i$ wokół jednorodnego pierścienia ($m_i = m, k_i = k$), zlinearyzowane równania ruchu $\mathbf{M}\ddot{\mathbf{u}} = -\mathbf{K}\mathbf{u}$ prowadzą do **relacji dyspersji fononów akustycznych**:
$$\omega_n = 2\sqrt{\frac{k}{m}}\left|\sin\left(\frac{q_n}{2}\right)\right|, \qquad q_n = \frac{2\pi n}{N}, \quad n = 0, 1, \dots, N-1.$$

---

## 4. Zadania do wykonania

### Zadanie 1: Kąt oderwania cząstki od sfery w funkcji prędkości początkowej $v_0$
1. Zmodyfikuj funkcję `simulate_particle_on_sphere()` w pliku [`constrained_particle.py`](./constrained_particle.py) tak, aby cząstka startowała ze szczytu sfery ($\theta(0) = 0$) z niezerową początkową prędkością styczną $v_0 = R\dot{\theta}(0) \ge 0$.
2. Używając `SymPy`, wyprowadź analityczny wzór na kąt oderwania $\cos\theta^*(v_0) = \frac{2}{3} + \frac{v_0^2}{3gR}$ i wyznacz prędkość krytyczną $v_{0,\max} = \sqrt{gR}$, powyżej której cząstka odrywa się natychmiast w punkcie $\theta^* = 0$.
3. Uruchom `solve_ivp` z detekcją zdarzenia `detachment_event` dla 20 wartości $v_0 / \sqrt{gR} \in [0, 1]$ i narysuj w `Matplotlib` zależność numerycznego kąta oderwania $\theta^*(v_0)$ oraz zasięgu rzutu $x_{\text{hit}}(v_0)$ na tle krzywej analitycznej.

### Zadanie 2: Niejednorodne masy $m_i$ oraz mody zlokalizowane w pierścieniu $N$ cząstek (łańcuch dwuatomowy)
1. W pliku [`particles.py`](./particles.py) zmodyfikuj tablicę mas `masses` dla $N = 24$ cząstek w dwóch wariantach:
   * **Wariant A (Pojedyncza lekka domieszka / defekt):** Ustaw `masses[0] = 0.25`, pozostawiając pozostałe `masses[i] = 1.0`.
   * **Wariant B (Sieć dwuatomowa):** Ustaw naprzemienne masy $m_{2j} = 1.0$ oraz $m_{2j+1} = 2.5$.
2. Wyznacz częstości własne $\omega_n$ oraz wektory własne za pomocą `scipy.linalg.eigh(K_mat, M_mat)`:
   * W Wariancie A zidentyfikuj **zlokalizowany mod domieszkowy o wysokiej częstości** leżący powyżej pasma akustycznego $2\sqrt{k/m}$ i zainicjuj symulację w C `integrate_ring_verlet_2d` tym wektorem własnym, sprawdzając, że drgania pozostają zlokalizowane wokół cząstki $i = 0$!
   * W Wariancie B narysuj relację dyspersji ukazującą **przerwę energetyczną (częstościową)** między **gałęzią akustyczną** i **gałęzią optyczną**.

### Zadanie 3: Klasyfikacja orbit wahadłowej maszyny Atwooda
1. W pliku [`constrained_particle.py`](./constrained_particle.py) zasymuluj wahadłową maszynę Atwooda startującą ze spoczynku ($r(0) = 1, \dot{r}(0) = \dot{\theta}(0) = 0$) dla kątów początkowych $\theta_0 \in \{\pi/6, \pi/4, \pi/3, \pi/2\}$ przy całkowalnym stosunku mas $M/m = 3$.
2. Narysuj odpowiadające im trajektorie przestrzenne $(x(t), y(t))$ i zweryfikuj zachowanie energii całkowitej $E(t) = T(t) + V(t)$.

### Zadanie 4: Wahadło sferyczne 3D z wykorzystaniem wygenerowanego solvera C (Opcjonalne / Bonus)
1. Cząstka o masie $m$ porusza się po powierzchni sfery o promieniu $\ell$ ($f(x, y, z) = x^2 + y^2 + z^2 - \ell^2 = 0$) we współrzędnych sferycznych $(\theta, \varphi)$:
   $$L(\theta, \varphi, \dot{\theta}, \dot{\varphi}) = \frac{1}{2}m\ell^2\left(\dot{\theta}^2 + \sin^2\theta\,\dot{\varphi}^2\right) + mg\ell\cos\theta.$$
2. Użyj klasy `LagrangianToC` (z pliku [`../002/lagrangian_to_c.py`](../002/lagrangian_to_c.py)), aby wygenerować i skompilować solver C dla $(\theta(t), \varphi(t))$, zweryfikuj zachowanie azymutalnego momentu pędu $p_\varphi = m\ell^2\sin^2\theta\,\dot{\varphi}$ i narysuj trójwymiarową trajektorię $(x, y, z)$ na półprzezroczystej sferze w `Matplotlib` (`projection="3d"`).
