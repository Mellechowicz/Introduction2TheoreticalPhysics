# Podstawy fizyki teoretycznej — Plan i materiały do laboratorium komputerowego

English version available in [`README.md`](./README.md).

---

## 1. Informacje o przedmiocie i zgodność z sylabusem

* **Nazwa przedmiotu:** Introduction to theoretical physics (*Podstawy fizyki teoretycznej*)
* **Kod przedmiotu:** `JCMPS.Ii10.14455.26` (Cykl dydaktyczny 2026/2027)
* **Jednostka organizacyjna:** Wydział Fizyki i Informatyki Stosowanej, Akademia Górniczo-Hutnicza w Krakowie
* **Kierunek studiów:** Computer Physics (*Fizyka Komputerowa*), Studia inżynierskie I stopnia, Semestr 5
* **Koordynator i wykładowca:** dr Andrzej P. Kądzielawa (`akadzielawa@agh.edu.pl`)
* **Wymiar godzinowy laboratorium:** 10 godzin (5 spotkań $\times$ 2 godziny lekcyjne) + 15 godzin pracy własnej nad indywidualnym projektem i raportem końcowym

### Efekty uczenia się weryfikowane na laboratorium

| Kod | Opis efektu uczenia się | Sposób weryfikacji |
| :--- | :--- | :--- |
| **W1** | Zna i rozumie znaczenie zasady najmniejszego działania, formalizmów Lagrange'a i Hamiltona, szczególnej teorii względności oraz równań Maxwella w zagadnieniach fizyki klasycznej i współczesnej. | Wykonanie ćwiczeń, Raport z projektu końcowego |
| **U1** | Potrafi rozwiązać podstawowe zagadnienia fizyki teoretycznej analitycznie (symbolicznie) lub numerycznie. | Aktywność na zajęciach, Wykonanie ćwiczeń, Raport końcowy |
| **U2** | Potrafi wyprowadzić równania ruchu w ramach formalizmu Lagrange'a lub Hamiltona dla klasycznego układu cząstek, rozwiązać je analitycznie lub numerycznie oraz przeanalizować uzyskane wyniki. | Aktywność na zajęciach, Wykonanie ćwiczeń, Raport końcowy |
| **K1** | Jest gotów do udziału w dyskusji w grupie z wykorzystaniem posiadanej wiedzy i umiejętności, racjonalnie uzasadniając proponowane rozwiązania fizyczne i obliczeniowe. | Aktywność na zajęciach, Obrona kodu i raportu |

---

## 2. Filozofia dydaktyczna i architektura pracy

Zamiast rozpoczynać zajęcia od niskopoziomowego zarządzania pamięcią w języku C i ręcznej arytmetyki wskaźników już na pierwszym spotkaniu, kurs został zaprojektowany jako **stopniowy, czteroetapowy potok fizyki obliczeniowej**:

```
[1. Działanie / Lagranżjan / Równanie pola]
                 │
                 ▼
[2. Wyprowadzenie symboliczne w SymPy] ──► Równania Eulera–Lagrange'a / Hamiltona, Prawa zachowania, Kod C
                 │
         ┌───────┴───────┐
         ▼               ▼
[3a. Prototyp w SciPy]   [3b. Skompilowana biblioteka C (gcc -O3 -shared -fPIC + ctypes)]
  solve_ivp / sparse       50x–150x przyspieszenie dla długich trajektorii, układów N ciał i PDE
         └───────┬───────┘
                 ▼
[4. Analiza fizyczna i wizualizacja w Matplotlib]
  Portrety fazowe, przekroje Poincarégo, trajektorie 3D, pola wektorowe i animacje
```

---

## 3. Plan 5 spotkań laboratoryjnych

| Spotkanie | Katalog | Tytuł i główny temat | Powiązanie z wykładami | Zagadnienie z sylabusa realizowane na zajęciach |
| :---: | :--- | :--- | :--- | :--- |
| **001** | [`001/`](./001/READMEpl.md) | **Obliczenia symboliczne i wizualizacja przestrzeni fazowej (`SymPy` + `Matplotlib`)** | Wykłady 001–003 (Równania Eulera–Lagrange'a, wahadło matematyczne, koralik na obracającej się obręczy, transformacja Legendre'a, portrety fazowe) | Analityczne/symboliczne wyprowadzanie równań ruchu, potencjały efektywne, analiza bifurkacji i portrety fazowe |

---

## 4. Szczegółowy opis poszczególnych spotkań

### Spotkanie 1: [`001/READMEpl.md`](./001/READMEpl.md) — `SymPy` oraz `Matplotlib`
* **Cele:** Opanowanie symbolicznego wyprowadzania równań Eulera–Lagrange'a z lagranżjanu $L(q, \dot{q}, t) = T - V$ oraz hamiltonianu $H(q, p, t) = \sum_i p_i \dot{q}_i - L$ w bibliotece `SymPy`, wyznaczania punktów równowagi i analitycznych rozwiązań dla małych drgań (`dsolve`), przekształcania wyrażeń symbolicznych do szybkich funkcji NumPy za pomocą `sympy.lambdify` oraz rysowania portretów fazowych i potencjałów efektywnych w `Matplotlib`.
* **Przykłady fizyczne z wykładów:**
  1. *Wahadło matematyczne* (Wykład 001 Przykład 1 i Wykład 003 Slajd 11): Portret fazowy ukazujący zamknięte orbity oscylacyjne ($E < mg\ell$), separatrysę ($E = mg\ell$) oraz otwarte trajektorie rotacyjne ($E > mg\ell$).
  2. *Koralik na obracającej się obręczy* (Wykład 001 Przykład 2): Symboliczne wyznaczenie potencjału efektywnego $V_{\text{eff}}(\theta)$, krytycznej prędkości kątowej $\omega_c = \sqrt{g/R}$ oraz bifurkacji widełkowej położeń równowagi.
  3. *Cząstka na sferze i maszyna Atwooda* (Wykłady 002–004): Symboliczna obsługa więzów holonomicznych metodą mnożników Lagrange'a $\lambda$ oraz kanonicznych nawiasów Poissona $\{q_i, p_j\} = \delta_{ij}$.

---

## 5. Przygotowanie środowiska pracy

### Wymagania wstępne
* **Kompilator C:** `gcc` (`-shared -fPIC`)
* **Python:** `python3 >= 3.10` z pakietami `numpy`, `scipy`, `sympy`, `matplotlib`

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy sympy matplotlib
```
