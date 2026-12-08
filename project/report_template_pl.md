# Raport z projektu końcowego — Podstawy fizyki teoretycznej (`JCMPS.Ii10.14455.26`)

* **Tytuł zagadnienia:** *[Wpisz tytuł swojego problemu fizycznego]*
* **Autor:** *[Imię, Nazwisko, Numer albumu]*
* **Kierunek studiów:** Fizyka Komputerowa (*Computer Physics*), Semestr 5 (2026/2027)
* **Prowadzący:** dr Andrzej P. Kądzielawa
* **Data:** *[RRRR-MM-DD]*

---

## 1. Sformułowanie problemu fizycznego i opis teoretyczny (Efekt uczenia się `W1`)

### 1.1 Opis układu, motywacja praktyczna i stopnie swobody
*Opisz badany układ fizyczny, jego geometrię, nałożone więzy $f_k(q, t) = 0$, wybór współrzędnych uogólnionych lub krzywoliniowych $q = (q_1, \dots, q_s)$, parametry fizyczne oraz krótkie odniesienie do zastosowań (np. robotyka, napędy kosmiczne, pułapki kwantowe lub sensory).*

### 1.2 Zasada wariacyjna, lagranżjan / hamiltonian lub równania pola
*Zapisz funkcjonał działania $S = \int L(q, \dot{q}, t)\,dt$ (lub czteropotencjał elektromagnetyczny $A^\mu$ / równanie Poissona / prawo Biota–Savarta) opisujący układ:*
$$L(q, \dot{q}, t) = \dots$$

### 1.3 Symetrie i prawa zachowania (twierdzenie Noether / nawiasy Poissona)
*Wskaż ciągłe symetrie układu (niezmienniczość względem przesunięć w czasie, współrzędne cykliczne, niezmienniczość Lorentza/cechowania) i podaj jawny wzór na co najmniej jedną całkę ruchu ($E, p_\varphi, P_x, \dots$), którą będziesz monitorować numerycznie.*

---

## 2. Wyprowadzenie symboliczne w `SymPy` (Efekty uczenia się `U1`, `U2`)

### 2.1 Symboliczne równania ruchu lub relacje polowe
*Przedstaw równania Eulera–Lagrange'a $\frac{d}{dt}\frac{\partial L}{\partial \dot{q}_i} - \frac{\partial L}{\partial q_i} = 0$ (lub równania Hamiltona / pola) wyprowadzone w `SymPy`:*
$$\ddot{q}_i = \dots$$

### 2.2 Punkty równowagi, linearyzacja i analityczne przypadki graniczne
*Przedstaw co najmniej jeden wzór kontrolny wyprowadzony w `SymPy` (np. częstość małych drgań, potencjał efektywny $V_{\text{eff}}(q)$, próg bifurkacji, dokładne pole na osi symetrii lub granicę nierelatywistyczną $v/c \ll 1$) użyty do walidacji kodu numerycznego.*

---

## 3. Implementacja numeryczna: `SciPy` oraz skompilowana biblioteka `C` (`U1`, `U2`)

### 3.1 Dyskretyzacja, wybór metody całkowania i interfejs `ctypes`
*Opisz algorytm skompilowany do biblioteki `.so` (np. RK4, symplektyczny Velocity Verlet, relatywistyczny algorytm Borisa lub nadrelaksacja SOR), wybrany krok czasowy $\Delta t$ lub oczko siatki $h$ oraz metodę referencyjną `SciPy` (`solve_ivp` / `spsolve` / `quad`).*

### 3.2 Porównanie wydajności i dokładności (`SciPy` vs. skompilowana biblioteka `C`)

| Parametr porównawczy | Solver referencyjny `SciPy` | Skompilowana biblioteka współdzielona `C` (`gcc -O3`) |
| :--- | :--- | :--- |
| **Algorytm / Tolerancja** | np. `DOP853` (`rtol=1e-9, atol=1e-11`) | np. `Verlet` / `Boris` / `RK4` ($\Delta t = 10^{-3}$) |
| **Liczba kroków / Rozmiar siatki** | $N = \dots$ | $N = \dots$ |
| **Czas wykonania [ms]** | $\dots\text{ ms}$ | $\dots\text{ ms}$ |
| **Współczynnik przyspieszenia (`t_scipy / t_c`)** | $1.0\times$ | **$\dots\times$ szybciej** |
| **Maks. różnica względem rozwiązania `SciPy`** | $0$ (referencja) | $\dots$ |
| **Maks. błąd względny całki ruchu ($\max_t |\Delta E| / |E_0|$)** | $\dots$ | $\dots$ |

---

## 4. Wyniki fizyczne i wizualizacje (`Matplotlib`)

*Zamieść 2–4 wykresy (`![Podpis](./nazwa_wykresu.png)`) z podpisanymi osiami, jednostkami i legendą oraz podaj fizyczną interpretację każdego rysunku:*

1. **Rysunek 1 — Trajektoria / Rozkład pola i porównanie z granicą analityczną:** *[Omów zgodność ze wzorem kontrolnym z Sekcji 2.2]*
2. **Rysunek 2 — Przestrzeń fazowa / Skan parametru i zachowanie całek ruchu:** *[Omów zmianę reżimów fizycznych oraz stabilność numeryczną]*

---

## 5. Wnioski (`K1`)

*Podsumuj w 4–6 zdaniach najważniejsze wnioski fizyczne, potwierdź spełnienie praw zachowania i granic analitycznych oraz wskaż, jakie obliczenia lub skany parametrów stały się możliwe dzięki akceleracji w języku C.*
