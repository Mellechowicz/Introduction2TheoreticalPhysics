# Raport z projektu końcowego — Podstawy fizyki teoretycznej (`JCMPS.Ii10.14455.26`)

* **Tytuł zagadnienia:** *[Wpisz tytuł swojego problemu fizycznego]*
* **Autor:** *[Imię, Nazwisko, Numer albumu]*
* **Kierunek studiów:** Fizyka Komputerowa (*Computer Physics*), Semestr 5 (2026/2027)
* **Prowadzący:** dr Andrzej P. Kądzielawa
* **Data:** *[RRRR-MM-DD]*

---

## 1. Sformułowanie problemu fizycznego i opis teoretyczny (Efekt uczenia się `W1`)

### 1.1 Opis układu i stopni swobody
*Opisz badany układ fizyczny, jego geometrię, nałożone więzy $f_k(q, t) = 0$, wybór współrzędnych uogólnionych lub krzywoliniowych $q = (q_1, \dots, q_s)$ oraz parametry fizyczne.*

### 1.2 Zasada wariacyjna, lagranżjan / hamiltonian lub równania pola
*Zapisz funkcjonał działania $S = \int L(q, \dot{q}, t)\,dt$ (lub czteropotencjał elektromagnetyczny $A^\mu$ / równanie Poissona) opisujący układ:*
$$L(q, \dot{q}, t) = T - V = \dots$$

### 1.3 Symetrie i prawa zachowania (twierdzenie Noether / nawiasy Poissona)
*Wskaż ciągłe symetrie układu (niezmienniczość względem przesunięcia w czasie, współrzędne cykliczne, niezmienniczość cechowania) oraz wynikające z nich całki ruchu ($E, p_i, \dots$).*

---

## 2. Wyprowadzenie symboliczne w `SymPy` (Efekty uczenia się `U1`, `U2`)

### 2.1 Symboliczne równania ruchu
*Przedstaw równania Eulera–Lagrange'a $\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = 0$ (lub równania Hamiltona / pola) wyprowadzone za pomocą biblioteki `SymPy`:*
$$\ddot{q}_i = \dots$$

### 2.2 Punkty równowagi, linearyzacja i przypadki graniczne
*Omów analityczne przypadki graniczne (np. przybliżenie małych drgań przez `sympy.dsolve`, potencjał efektywny $V_{\text{eff}}(q)$, parametry krytyczne bifurkacji lub granicę nierelatywistyczną $v/c \ll 1$).*

---

## 3. Implementacja numeryczna: `SciPy` oraz skompilowana biblioteka `C` (`U1`, `U2`)

### 3.1 Dyskretyzacja i wybór metody całkowania
*Wyjaśnij zastosowaną metodę numeryczną (np. metoda Rungego–Kutty 4. rzędu RK4, symplektyczny algorytm Velocity Verlet lub metoda nadrelaksacji SOR w języku C, zweryfikowana względem `scipy.integrate.solve_ivp` lub `scipy.sparse.linalg.spsolve`).*

### 3.2 Porównanie wydajności i dokładności (`SciPy` vs. skompilowana biblioteka `C`)

| Parametr porównawczy | Solver referencyjny `SciPy` | Skompilowana biblioteka współdzielona `C` (`gcc -O3`) |
| :--- | :--- | :--- |
| **Algorytm / Tolerancja** | np. `DOP853` (`rtol=1e-9`) | np. `RK4` ($\Delta t = 10^{-3}$) |
| **Liczba kroków / Rozmiar siatki** | $N = \dots$ | $N = \dots$ |
| **Czas wykonania [ms]** | $\dots\text{ ms}$ | $\dots\text{ ms}$ |
| **Współczynnik przyspieszenia** | $1.0\times$ | **$\dots\times$ szybciej** |
| **Maks. błąd względny całki ruchu ($\Delta E / E_0$)** | $\dots$ | $\dots$ |

---

## 4. Wyniki fizyczne i wizualizacje (`Matplotlib`)

*Zamieść 2–4 wykresy wygenerowane przez Twoje skrypty w `Matplotlib` (np. trajektorie, portrety fazowe, przekroje Poincarégo, potencjały efektywne lub linie pola wektorowego) wraz z fizyczną interpretacją każdego rysunku.*

1. **Rysunek 1 — Trajektoria / Rozkład pola:** *[Interpretacja fizyczna]*
2. **Rysunek 2 — Przestrzeń fazowa / Przekrój Poincarégo / Prawa zachowania:** *[Interpretacja fizyczna]*

---

## 5. Wnioski (`K1`)

*Podsumuj wnioski fizyczne wynikające z analizy symbolicznej i numerycznej, oceń zachowanie całek ruchu i zgodność z przypadkami granicznymi oraz wskaż, w jaki sposób akceleracja w języku C umożliwiła przeprowadzenie skanów parametrów lub obliczeń o wysokiej rozdzielczości.*
