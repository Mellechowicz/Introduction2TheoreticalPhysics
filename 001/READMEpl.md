# Laboratorium 001 — Mechanika symboliczna i wizualizacja przestrzeni fazowej (`SymPy` + `Matplotlib`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć

Podczas pierwszego spotkania skupiamy się na **obliczeniach symbolicznych (`SymPy`)** oraz **wizualizacji naukowej (`Matplotlib`)**, nie przejmując się jeszcze niskopoziomowymi solverami numerycznymi ani kompilacją języka C. Na zajęciach nauczysz się:

1. Konstruować funkcję Lagrange'a (lagranżjan) $L(q, \dot{q}, t) = T - V$ bezpośrednio z transformacji współrzędnych kartezjańskich do współrzędnych uogólnionych $r_a = r_a(q_1, \dots, q_s, t)$ (Wykład 001, Slajd 10).
2. Wyprowadzać symbolicznie **równania Eulera–Lagrange'a**:
   $$\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = 0, \qquad i = 1, \dots, s.$$
3. Wykonywać symboliczną **transformację Legendre'a** w celu wyznaczenia **hamiltonianu** (Wykład 003, Slajdy 7–10):
   $$p_i = \frac{\partial L}{\partial \dot{q}_i}, \qquad H(q, p, t) = \sum_{i=1}^s p_i \dot{q}_i - L(q, \dot{q}, t),$$
   oraz badać całki ruchu za pomocą **nawiasów Poissona** $\{f, H\} = \sum_i \left(\frac{\partial f}{\partial q_i}\frac{\partial H}{\partial p_i} - \frac{\partial f}{\partial p_i}\frac{\partial H}{\partial q_i}\right)$.
4. Przekształcać wyrażenia symboliczne `SymPy` w szybkie, zwektoryzowane funkcje `NumPy` za pomocą `sympy.lambdify` oraz rysować **potencjały efektywne**, **diagramy bifurkacyjne** i **portrety fazowe** w bibliotece `Matplotlib`.

---

## 2. Pliki w katalogu `001/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`example_sympy.py`](./example_sympy.py) | Symboliczne wyprowadzenie równania ruchu wahadła matematycznego 1D, transformacja Legendre'a do $H(\theta, p_\theta)$, analityczne rozwiązanie dla małych kątów przez `sympy.dsolve` oraz eksport do formatu LaTeX i kodu C (`ccode`). |
| [`phase_portraits.py`](./phase_portraits.py) | Wykorzystuje `SymPy` + `lambdify` + `Matplotlib` do wygenerowania: (1) portretu fazowego wahadła matematycznego z orbitami oscylacyjnymi, rotacyjnymi i separatrysą $E = mg\ell$ (Wykład 003, Slajd 11) oraz (2) potencjału efektywnego $V_{\text{eff}}(\theta)$ i bifurkacji widełkowej koralika na obracającej się obręczy (Wykład 001, Przykład 2, Slajdy 16–17). |
| [`tasks_starter.py`](./tasks_starter.py) | Funkcje pomocnicze mechaniki symbolicznej (`euler_lagrange_equations`, `legendre_transform`, `poisson_bracket`) oraz kod startowy dla klasycznej i wahadłowej maszyny Atwooda (Wykład 004, Slajdy 11–12). |

### Uruchamianie przykładów

```bash
python3 example_sympy.py
python3 phase_portraits.py
python3 tasks_starter.py
```

---

## 3. Wprowadzenie fizyczne z Wykładów 001–004

### A. Portret fazowy wahadła matematycznego (Wykład 001 Przykład 1 i Wykład 003 Slajd 11)
Dla punktu materialnego o masie $m$ zawieszonego na nieważkim pręcie o długości $\ell$ w jednorodnym polu grawitacyjnym $g$:
$$L(\theta, \dot{\theta}) = \frac{1}{2}m\ell^2\dot{\theta}^2 + mg\ell\cos\theta, \qquad p_\theta = \frac{\partial L}{\partial \dot{\theta}} = m\ell^2\dot{\theta}, \qquad H(\theta, p_\theta) = \frac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta = E.$$
W przestrzeni fazowej $(\theta, p_\theta)$:
* Dla $-mg\ell < E < mg\ell$ trajektorie są **krzywymi zamkniętymi**, odpowiadającymi drganiom okresowym (libracjom).
* Dla $E > mg\ell$ trajektorie są **krzywymi otwartymi**, odpowiadającymi pełnym obrotom (rotacjom).
* Krzywa $E = +mg\ell$ łącząca niestabilne punkty siodłowe $\theta = \pm\pi, p_\theta = 0$ to **separatrysa** (o nieskończonym okresie ruchu $T = \infty$).
* Na mocy **twierdzenia Liouville'a** (Wykład 003, Slajd 15) pole prędkości przepływu fazowego $\dot{\mathbf{z}} = (\dot{\theta}, \dot{p}_\theta)$ jest bezźródłowe:
  $$\nabla \cdot \dot{\mathbf{z}} = \frac{\partial \dot{\theta}}{\partial \theta} + \frac{\partial \dot{p}_\theta}{\partial p_\theta} = \frac{\partial^2 H}{\partial \theta \partial p_\theta} - \frac{\partial^2 H}{\partial p_\theta \partial \theta} = 0.$$

### B. Koralik na obracającej się obręczy (Wykład 001 Przykład 2, Slajdy 16–17)
Koralik o masie $m$ porusza się bez tarcia po kołowej obręczy o promieniu $R$, obracającej się wokół pionowej średnicy ze stałą prędkością kątową $\omega$. Wychodząc ze współrzędnych kartezjańskich w 3D:
$$x = R\sin\theta\cos(\omega t), \qquad y = R\sin\theta\sin(\omega t), \qquad z = -R\cos\theta,$$
`SymPy` automatycznie upraszcza $T = \frac{1}{2}m(\dot{x}^2 + \dot{y}^2 + \dot{z}^2)$ oraz $V = mgz$ do postaci:
$$L(\theta, \dot{\theta}) = \frac{1}{2}mR^2\dot{\theta}^2 - V_{\text{eff}}(\theta), \qquad V_{\text{eff}}(\theta) = -mgR\cos\theta - \frac{1}{2}mR^2\omega^2\sin^2\theta.$$
Punkty równowagi spełniają warunek $\frac{dV_{\text{eff}}}{d\theta} = mgR\sin\theta\left(1 - \frac{\omega^2 R}{g}\cos\theta\right) = 0$. Gdy $\omega$ przekracza wartość krytyczną $\omega_c = \sqrt{g/R}$, dolne położenie równowagi $\theta = 0$ traci stabilność i ulega bifurkacji widełkowej na dwa symetryczne, stabilne położenia równowagi spełniające $\cos\theta^* = \frac{g}{\omega^2 R} = \left(\frac{\omega_c}{\omega}\right)^2$.

---

## 4. Zadania do wykonania

Wykonaj poniższe zadania, rozbudowując skrypt [`tasks_starter.py`](./tasks_starter.py) (lub tworząc własny plik `lab001_solutions.py`):

### Zadanie 1: Klasyczna i wahadłowa maszyna Atwooda (Wykład 004, Slajdy 11–12)
1. Przeanalizuj funkcję `demo_atwood_and_poisson()` w pliku [`tasks_starter.py`](./tasks_starter.py).
2. Dla klasycznej maszyny Atwooda o jednym stopniu swobody ($L = \frac{1}{2}(m+M)\dot{x}^2 + (m-M)gx$) użyj `sympy.dsolve`, aby wyznaczyć dokładne rozwiązanie analityczne $x(t)$ dla warunków początkowych $x(0) = x_0, \dot{x}(0) = v_0$. Następnie narysuj w `Matplotlib` paraboliczne trajektorie fazowe $p_x^2 = 2(m+M)[E + (m-M)gx]$ dla trzech wartości energii $E$ oraz dwóch stosunków mas ($m > M$ oraz $m = M$, kiedy współrzędna $x$ staje się współrzędną cykliczną!).
3. Dla wahadłowej maszyny Atwooda (2 stopnie swobody: $r, \theta$) sprawdź za pomocą `poisson_bracket`, że $\{H, H\} = 0$, podczas gdy $\{p_\theta, H\} \neq 0$ (wyjaśnij fizycznie, dlaczego moment pędu $p_\theta$ nie jest zachowany).

### Zadanie 2: Cząstka zsuwająca się ze sfery metodą mnożników Lagrange'a (Wykład 002 Slajd 18 i Wykład 003 Slajdy 5–6)
1. Zdefiniuj lagranżjan o 2 stopniach swobody we współrzędnych biegunowych $L(r, \theta, \dot{r}, \dot{\theta}) = \frac{1}{2}m(\dot{r}^2 + r^2\dot{\theta}^2) - mgr\cos\theta$ oraz więz holonomiczny $f(r) = r - R = 0$.
2. Zapisz rozszerzone równania Eulera–Lagrange'a z mnożnikiem Lagrange'a $\lambda$:
   $$\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = \lambda \frac{\partial f}{\partial q_i}, \qquad q_i \in \{r, \theta\}.$$
3. Nałóż w `SymPy` warunek ruchu po powierzchni sfery $r(t) = R$ ($\dot{r} = \ddot{r} = 0$), aby wyrazić siłę reakcji normalnej $N = \lambda(\theta, \dot{\theta})$ oraz równanie ruchu kątowego $\ddot{\theta}$.
4. Podstaw zasadę zachowania energii $\frac{1}{2}mR^2\dot{\theta}^2 + mgR\cos\theta = mgR$ (start ze spoczynku na szczycie sfery $\theta = 0$) do wyrażenia na $\lambda(\theta, \dot{\theta})$ w `SymPy` i rozwiąż równanie $\lambda(\theta^*) = 0$ za pomocą `sp.solve`, udowadniając symbolicznie, że cząstka odrywa się od sfery pod kątem $\cos\theta^* = \frac{2}{3}$ ($\theta^* \approx 48.19^\circ$).

### Zadanie 3: Portret fazowy obracającej się obręczy powyżej punktu bifurkacji w `Matplotlib`
1. Korzystając z hamiltonianu koralika na obracającej się obręczy:
   $$H(\theta, p_\theta) = \frac{p_\theta^2}{2mR^2} + V_{\text{eff}}(\theta) = \frac{p_\theta^2}{2mR^2} - mgR\cos\theta - \frac{1}{2}mR^2\omega^2\sin^2\theta,$$
   napisz funkcję w Pythonie używającą `sp.lambdify` oraz `Matplotlib` (`contourf`, `contour`, `streamplot`), która narysuje obok siebie portret fazowy $(\theta, p_\theta)$ dla:
   * Rotacji podkrytycznej: $\omega / \omega_c = 0.7$,
   * Rotacji nadkrytycznej: $\omega / \omega_c = 1.5$.
2. Na wykresie nadkrytycznym ($\omega / \omega_c = 1.5$) wyróżnij **ósemkową separatrysę homokliniczną** przechodzącą przez niestabilny punkt siodłowy $(\theta = 0, p_\theta = 0)$ ($E_{\text{sep}} = V_{\text{eff}}(0) = -mgR$) oraz zaznacz dwa stabilne punkty równowagi $\theta^* = \pm\arccos(1/1.5^2)$.

### Zadanie 4: Rozwinięcie szeregowe okresu drgań wahadła dla dużych amplitud (Opcjonalne / Bonus)
1. Z zasady zachowania energii $E = \frac{1}{2}m\ell^2\dot{\theta}^2 - mg\ell\cos\theta = -mg\ell\cos\theta_{\max}$ wyraź dokładny okres drgań $T(\theta_{\max})$ jako całkę oznaczoną:
   $$\frac{T(\theta_{\max})}{T_0} = \frac{\sqrt{2}}{\pi} \int_0^{\theta_{\max}} \frac{d\theta}{\sqrt{\cos\theta - \cos\theta_{\max}}}, \qquad T_0 = 2\pi\sqrt{\frac{\ell}{g}}.$$
2. Użyj `SymPy` (`sp.series`), aby rozwinąć wyrażenie podcałkowe dla małych amplitud i wyprowadzić poprawki perturbacyjne $T(\theta_{\max}) / T_0 \approx 1 + \frac{1}{16}\theta_{\max}^2 + \frac{11}{3072}\theta_{\max}^4$.
3. Porównaj na wykresie w `Matplotlib` przybliżenie małych kątów ($T/T_0 = 1$) oraz rozwinięcia rzędu 2. i 4. w funkcji amplitudy $\theta_{\max} \in (0, \pi)$.
