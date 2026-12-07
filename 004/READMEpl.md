# Laboratorium 004 — Cząstka naładowana w skrzyżowanych polach E i B (Część I): Tensor pola, transformacje Lorentza i filtr prędkości Wiena (`SymPy` + `SciPy`)

English version available in [`README.md`](./README.md).

---

## 1. Cele zajęć i motywacja przemysłowa

Spotkania 004 oraz 005 poświęcone są jednemu z najważniejszych modeli mechaniki relatywistycznej i elektrodynamiki klasycznej — **ruchowi relatywistycznej cząstki naładowanej w skrzyżowanych polach elektrycznym i magnetycznym ($\mathbf{E} \perp \mathbf{B}$)**, wyprowadzonemu bezpośrednio na **Wykładzie 006 (Slajdy 7–15)** oraz **Wykładzie 009 (Slajdy 3, 8–10, 12)** i realizującemu **Temat laboratoryjny 2 z sylabusa** (*rozwiązywanie równania ruchu cząstki naładowanej w polach zewnętrznych*).

> **Dlaczego ten model ma kluczowe znaczenie w przemyśle?**
> * **Przemysł kosmiczny (silniki plazmowe Halla):** Napędy elektryczne utrzymujące na orbicie satelity SpaceX Starlink, OneWeb, sondy ESA BepiColombo oraz NASA Psyche wykorzystują skrzyżowane osiowe pole $\mathbf{E}$ i radialne pole $\mathbf{B}$ ($E \ll cB$) do uwięzienia elektronów w zamkniętym azymutalnym prądzie dryfu $\mathbf{E}\times\mathbf{B}$, podczas gdy cięższe jony gazu roboczego są przyspieszane osiowo, generując ciąg.
> * **Przemysł półprzewodnikowy (rozpylanie magnetronowe / magnetron sputtering):** Cienkie warstwy metaliczne i tlenkowe w procesorach oraz ogniwach fotowoltaicznych nakłada się w magnetronach, w których cykloidalny dryf $\mathbf{E}\times\mathbf{B}$ więzi elektrony plazmy tuż nad tarczą.
> * **Nanofabrykacja i spektrometria mas (filtry prędkości Wiena):** Warunek braku ugięcia toru $\mathbf{v} = \mathbf{E}\times\mathbf{B}/B^2$ z **Wykładu 009, Slajd 10** służy do selekcji monoenergetycznych wiązek jonów w implantatorach płytek krzemowych oraz mikroskopach FIB (*Focused Ion Beam*).

Na **Spotkaniu 004** (`004/`) wyprowadzisz symbolicznie niezmienniki i transformacje pola w `SymPy`, przetestujesz relatywistyczne trajektorie w `SciPy` oraz rozwiążesz **2 konkretne zadania**. (Na **Spotkaniu 005** przyspieszymy obliczenia 3D oraz niejednorodny dryf $\nabla B$ za pomocą skompilowanej biblioteki C.)

---

## 2. Pliki w katalogu `004/`

| Plik | Przeznaczenie |
| :--- | :--- |
| [`field_tensor_and_lorentz_boost.py`](./field_tensor_and_lorentz_boost.py) | Symboliczna konstrukcja w `SymPy` tensorów $F^{\mu\nu}$ i $\tilde{F}^{\mu\nu}$, dowód niezmienniczości $B^2 - E^2/c^2$ oraz $\mathbf{E}\cdot\mathbf{B}$, wyznaczenie pchnięcia Lorentza do układu czystego pola $\mathbf{B}'$ lub $\mathbf{E}'$ oraz lagranżjan relatywistyczny w cechowaniu Landaua. |
| [`crossed_fields_scipy.py`](./crossed_fields_scipy.py) | Relatywistyczny integrator `SciPy` (`DOP853`) `integrate_crossed_fields_scipy(...)` oraz transformacja linii świata `lorentz_boost_trajectory_x(...)` demonstrujące trzy reżimy ($E < cB$, $E = cB$, $E > cB$). |

---

## 3. Pierwsze uruchomienie i kontrola poprawności

Najpierw uruchom oba gotowe skrypty w katalogu `004/`:
```bash
cd 004
python3 field_tensor_and_lorentz_boost.py
python3 crossed_fields_scipy.py --no-show
```

| Skrypt | Oczekiwany wynik kontrolny w konsoli | Zapisany wykres |
| :--- | :--- | :--- |
| `field_tensor_and_lorentz_boost.py` | `Invariance check = 0`; `Pure-magnetic frame: beta = Ey/(Bz*c)` | *(wyjście symboliczne)* |
| `crossed_fields_scipy.py` | `Max energy error ~ 1e-13`; `Max canonical P_x error ~ 1e-13` | `crossed_fields_regimes.png` |

---

## 4. Sformułowanie teoretyczne (Wykłady 006 i 009)

### A. Relatywistyczny lagranżjan i równania ruchu we współrzędnych $(\mathbf{r}, \mathbf{p})$
Zgodnie z **Wykładem 006, Slajd 7** oraz **Wykładem 009, Slajdy 3 i 12**, cząstka o ładunku $q$ i masie spoczynkowej $m$ w potencjałach $(\phi, \mathbf{A})$ opisana jest lagranżjanem:
$$L(\mathbf{r}, \mathbf{v}) = -\frac{mc^2}{\gamma} - q\phi(\mathbf{r}, t) + q\,\mathbf{v}\cdot\mathbf{A}(\mathbf{r}, t), \qquad \gamma = \frac{1}{\sqrt{1 - v^2/c^2}}.$$
Dla jednorodnych pól skrzyżowanych $\mathbf{E} = (0, E_y, 0)$ oraz $\mathbf{B} = (0, 0, B_z)$ w **cechowaniu Landaua** $\phi = -E_y y$, $\mathbf{A} = (-B_z y, 0, 0)$ współrzędne $x, z$ oraz czas $t$ są cykliczne, co daje zachowane pędy uogólnione $P_x = p_x - qB_z y$, $P_z = p_z$ oraz zachowaną energię całkowitą $\mathcal{E} = \gamma mc^2 - qE_y y$.

Numerycznie całkujemy bezpośrednio położenie $\mathbf{r}$ oraz relatywistyczny pęd kinetyczny $\mathbf{p} = \gamma m\mathbf{v}$:
$$\frac{d\mathbf{r}}{dt} = \mathbf{v} = \frac{\mathbf{p}}{m\gamma(\mathbf{p})}, \qquad \frac{d\mathbf{p}}{dt} = q\left(\mathbf{E} + \mathbf{v}\times\mathbf{B}\right), \qquad \gamma(\mathbf{p}) = \sqrt{1 + \frac{|\mathbf{p}|^2}{(mc)^2}},$$
co automatycznie gwarantuje $|\mathbf{v}| < c$ dla dowolnie dużego pędu $|\mathbf{p}|$!

### B. Transformacja Lorentza pola i trzy reżimy fizyczne (Wykład 009, Slajd 10)
Przy przejściu do układu $S'$ poruszającego się wzdłuż osi $+\hat{\mathbf{x}}$ (kierunek $\mathbf{E}\times\mathbf{B}$) z prędkością $\mathbf{V} = \beta c\,\hat{\mathbf{x}}$ oraz $\gamma_B = (1 - \beta^2)^{-1/2}$:
$$E_y' = \gamma_B(E_y - \beta c B_z), \qquad cB_z' = \gamma_B(cB_z - \beta E_y), \qquad B'^2 - \frac{E'^2}{c^2} = B_z^2 - \frac{E_y^2}{c^2} = \text{const}.$$

1. **Reżim magnetyczny ($E_y < cB_z$):** Wybór $\beta = E_y / (cB_z) < 1$ daje $\mathbf{E}' = \mathbf{0}$ oraz $B_z' = B_z / \gamma_B$! W układzie $S'$ cząstka zakreśla zwykły okrąg cyklotronowy, który po powrocie do układu laboratoryjnego $S$ staje się **cykloidą / trochoidą dryfującą wzdłuż $+\hat{\mathbf{x}}$** z uniwersalną prędkością $v_d = E_y / B_z$.
2. **Próg krytyczny ($E_y = cB_z$):** Niezmiennik zerowy $B^2 - E^2/c^2 = 0$ („jak światło”); granica uwięzienia magnetycznego.
3. **Reżim elektryczny ($E_y > cB_z$):** Wybór $\beta = cB_z / E_y < 1$ daje $\mathbf{B}' = \mathbf{0}$; w $S'$ cząstka podlega jednostajnemu przyspieszeniu hiperbolicznemu w czystym polu elektrycznym ($|\mathbf{v}| \to c$).

---

## 5. Zadania do wykonania (2 zadania)

Pracujemy w jednostkach bezwymiarowych $c = 1, B_z = 1$ (długość w jednostkach $mc/(qB_z)$, czas w $m/(qB_z)$). Utwórz skrypt `moje_lab004.py` w katalogu `004/`, aby rozwiązać poniższe dwa zadania.

### Zadanie 1: Filtr prędkości Wiena — wiązka nieugięta oraz niezależność od masy i ładunku

Zamodeluj przemysłowy **selekcjoner prędkości Wiena** (*Wykład 009, Slajd 10*) o skrzyżowanych polach $\mathbf{E} = (0, 0.35, 0)$ oraz $\mathbf{B} = (0, 0, 1.0)$ ($c = 1.0$), którego teoretyczna prędkość przepuszczania wynosi $v_W = E_y / B_z = 0.35$.

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj funkcję `integrate_crossed_fields_scipy` z pliku `crossed_fields_scipy.py`.
2. **Część A — Dyspersja prędkościowa:** Dla jonu odniesienia ($q = 1.0, m = 1.0$) wykonaj pętlę po 5 prędkościach początkowych wystrzelonych poziomo z początku układu (`r0 = [0, 0, 0]`, `v0 = [speed, 0, 0]`):
   `speeds = [0.20, 0.28, 0.35, 0.42, 0.50]`
   Zcałkuj każdą trajektorię do czasu `t_max = 26.0` (`n_eval = 1500`).
3. **Część B — Niezależność warunku rezonansowego od znaku ładunku i masy przy $v_0 = v_W = 0.35$:** Przeprowadź dwie dodatkowe symulacje dokładnie dla prędkości Wiena `v0 = [0.35, 0.0, 0.0]`:
   * **Elektron / jon ujemny** (`q = -1.0, m = 1.0`),
   * **Ciężki jon dodatni** (`q = +1.0, m = 5.0`).
4. Wypisz w konsoli `np.max(np.abs(res["r"][:, 1]))` dla wszystkich trzech wiązek o prędkości $v_0 = 0.35$, potwierdzając brak odchylenia poprzecznego z dokładnością maszynową (`< 1e-12`).
5. **Wizualizacja (`Matplotlib`):** Sporządź dwupanelowy wykres (`problem1_wien_filter.png`):
   * **Panel lewy:** Tory $(x(t), y(t))$ dla 5 prędkości z Części A w zakresie $x \in [0, 10]$ wraz z narysowaną przesłoną kolimatora w $x = 8.0$ posiadającą szczelinę przepuszczającą $y \in [-0.08, +0.08]$, pokazującą, że przez szczelinę przechodzi wyłącznie wiązka $v_0 = 0.35$.
   * **Panel prawy:** Wykres $y(t)$ od czasu $t$ dla trzech cząstek o prędkości $v_0 = 0.35$ ($(q=+1, m=1)$, $(q=-1, m=1)$, $(q=+1, m=5)$) zestawiony z ciężkim jonem poza rezonansem (`v0 = [0.42, 0, 0], q = 1, m = 5`).

---

### Zadanie 2: Transformacja cykloidy laboratoryjnej w dokładny okrąg w układzie poruszającym się $S'$

Zweryfikuj numerycznie **Wykład 009, Slajd 10**: cząstka startująca ze spoczynku w skrzyżowanych polach dla $E_y < cB_z$ porusza się po idealnym okręgu po przetransformowaniu jej linii świata do układu $S'$ pędzącego z prędkością $\beta = E_y / (cB_z)$!

**Szczegółowa instrukcja krok po kroku:**
1. Zaimportuj `integrate_crossed_fields_scipy` oraz `lorentz_boost_trajectory_x` z pliku `crossed_fields_scipy.py`.
2. Ustaw `q = 1.0, m = 1.0, c = 1.0, Ey = 0.6, Bz = 1.0` i oblicz ruch cząstki startującej **ze spoczynku z początku układu** (`r0 = [0, 0, 0], v0 = [0, 0, 0]`) do czasu `t_max = 35.0`, `n_eval = 3000`.
3. Wyznacz parametry pchnięcia Lorentza z Wykładu 009, Slajd 10:
   * `beta = Ey / (c * Bz)` (`= 0.6`),
   * `gamma_B = 1.0 / np.sqrt(1.0 - beta**2)` (`= 1.25`),
   * Pole magnetyczne w układzie $S'$: `Bz_prime = Bz / gamma_B` (`= 0.8`, przy czym `Ey_prime = 0.0`).
4. Przetransformuj linię świata `(res["t"], res["r"])` do układu $S'$ jednym wywołaniem:
   ```python
   t_prime, r_prime = lorentz_boost_trajectory_x(res["t"], res["r"], beta=beta, c=c)
   ```
5. **Kontrola analityczna promienia okręgu w $S'$:**
   * Ponieważ w układzie $S$ cząstka startuje ze spoczynku, w układzie $S'$ jej prędkość początkowa wynosi $\mathbf{v}'(0) = (-\beta c, 0, 0)$ z czynnikiem Lorentza $\gamma' = \gamma_B = 1.25$, a początkowa siła magnetyczna $q\,\mathbf{v}'(0)\times\mathbf{B}' = +q\beta c B_z'\,\hat{\mathbf{y}}$ zakrzywia tor wokół środka $(0, R')$ o relatywistycznym promieniu Larmora:
     $$R' = \frac{\gamma_B m \beta c}{|q| B_z'} = \frac{\gamma_B^2 m \beta c}{|q| B_z}.$$
   * Dla $\beta = 0.6, \gamma_B = 1.25$ oblicz `R_theory = gamma_B**2 * m * beta * c / (abs(q) * Bz)` i sprawdź, że `R_theory == 0.9375`, a maksymalne wychylenie poprzeczne w układzie laboratoryjnym wynosi dokładnie `2 * R_theory == 1.875`!
   * Oblicz maksymalne odchylenie numerycznych punktów od tego okręgu:
     `circle_err = np.max(np.abs(np.hypot(r_prime[:, 0], r_prime[:, 1] - R_theory) - R_theory))`
     i wypisz je w konsoli (kontrola poprawności: `circle_err < 1e-9`!).
6. **Wizualizacja (`Matplotlib`):** Sporządź dwupanelowy wykres (`problem2_lorentz_boost_circle.png`):
   * **Panel lewy:** Cykloida laboratoryjna $(x(t), y(t))$ w układzie $S$ z poziomą linią przerywaną na wysokości $y_{\max} = 2R' = 1.875$.
   * **Panel prawy:** Przetransformowana trajektoria $(x'(t'), y'(t'))$ w układzie $S'$ (`ax.set_aspect("equal")`) nałożona na przerywany okrąg analityczny o promieniu $R' = 0.9375$ i środku $(0, 0.9375)$.
