# Projekt indywidualny i raport końcowy — Podstawy fizyki teoretycznej

English version available in [`README.md`](./README.md).

---

## 1. Informacje ogólne i warunki zaliczenia kursu

Zgodnie z sylabusem przedmiotu (`JCMPS.Ii10.14455.26`), 10-godzinny cykl laboratorium komputerowego kończy się realizacją **indywidualnego projektu oraz przygotowaniem zwięzłego raportu** z rozwiązania **oryginalnego problemu fizycznego** przy użyciu technik obliczeniowych poznanych na spotkaniach 001–005.

* **Termin oddania raportu:** W ciągu **jednego tygodnia** od ostatnich zajęć laboratoryjnych (przesłany prowadzącemu: dr Andrzej P. Kądzielawa, `akadzielawa@agh.edu.pl`).
* **Wymagane elementy zgłoszenia:**
  1. **Zwięzły raport** (w formacie Markdown/PDF na bazie szablonu [`report_template_pl.md`](./report_template_pl.md) lub [`report_template_en.md`](./report_template_en.md)),
  2. **Powtarzalny kod źródłowy** (skrypty `.py` oraz pliki źródłowe biblioteki `.c`, które kompilują się i uruchamiają bez błędów).

---

## 2. Wymagany warsztat techniczny (4 filary kursu)

Każdy projekt końcowy musi łączyć cztery techniki poznane na zajęciach:

1. **Sformułowanie teoretyczne i wyprowadzenie symboliczne (`SymPy` — Spotkanie 001):**
   * Wyjdź od podstawowej zasady fizycznej (działanie $S = \int L\,dt$, lagranżjan $L(q, \dot{q}, t)$, hamiltonian $H(q, p, t)$, czteropotencjał $A^\mu$ lub równanie Maxwella/Poissona).
   * Użyj `SymPy` do wyprowadzenia równań ruchu, sprawdzenia praw zachowania (całki Noether lub nawiasy Poissona), analizy punktów równowagi/przypadków granicznych lub wygenerowania wyrażeń w języku C przez `ccode`.
2. **Referencyjne rozwiązanie numeryczne (`SciPy` — Spotkanie 002):**
   * Zbuduj prototyp i zweryfikuj swoje równania za pomocą `scipy.integrate.solve_ivp`, `scipy.sparse.linalg.spsolve`, `scipy.linalg.eigh` lub `scipy.integrate.quad`.
3. **Wysokowydajna skompilowana biblioteka C (`gcc` + `ctypes` — Spotkanie 002):**
   * Skompiluj główny solver numeryczny (RK4, Velocity Verlet lub relaksację PDE) do biblioteki współdzielonej (`.so`) przy użyciu `gcc -O3 -shared -fPIC` (lub [`CSharedLibraryCompiler`](../002/ccompiler.py)), wywołaj go z poziomu Pythona przez `ctypes` i zamieść w raporcie pomiar przyspieszenia względem `SciPy` / czystego Pythona.
4. **Wizualizacja naukowa i analiza fizyczna (`Matplotlib` — Spotkania 001–005):**
   * Przygotuj czytelne, poprawnie opisane wykresy (portrety fazowe, przekroje Poincarégo, trajektorie 3D, potencjały efektywne, rozkłady pól wektorowych oraz błędy zachowania całek ruchu) i zinterpretuj zaobserwowane zjawiska fizyczne.

### Szablon startowy
Uruchom skrypt [`starter_pipeline.py`](./starter_pipeline.py), aby zobaczyć kompletny przykład łączący wszystkie cztery kroki dla **wahadła Kapicy (dynamicznej stabilizacji odwróconego wahadła przez drgania punktu zawieszenia)**:
```bash
python3 starter_pipeline.py
```

---

## 3. Kryteria oceny (powiązane z efektami uczenia się z sylabusa)

| Kryterium | Efekt z sylabusa | Waga | Co podlega ocenie |
| :--- | :---: | :---: | :--- |
| **1. Sformułowanie teoretyczne** | **W1** | **20%** | Poprawny lagranżjan / hamiltonian / równanie pola, wybór współrzędnych uogólnionych lub krzywoliniowych, więzy oraz identyfikacja symetrii i całek ruchu. |
| **2. Analiza symboliczna (`SymPy`)** | **U1, U2** | **25%** | Poprawne wyprowadzenie równań ruchu w `SymPy`, pędy kanoniczne, analiza małych drgań lub granic analitycznych oraz automatyczny eksport wyrażeń. |
| **3. Rozwiązanie numeryczne (`SciPy` + skompilowane `C`)** | **U1, U2** | **30%** | Właściwy dobór metody całkowania, kompilacja biblioteki współdzielonej C przez `ctypes`, zgodność rozwiązania `SciPy` i C, zachowanie całek ruchu ($\Delta E / E_0$) oraz pomiar przyspieszenia. |
| **4. Wizualizacja (`Matplotlib`) i wnioski fizyczne** | **U2, K1** | **25%** | Czytelność i kompletność rysunków (przestrzeń fazowa, trajektorie/pola, porównanie parametrów) oraz merytoryczne uzasadnienie wniosków fizycznych w raporcie. |

---

## 4. Proponowane oryginalne tematy projektowe

Możesz wybrać jeden z **15 poniższych tematów** (każdy wykracza poza przykłady z zajęć, wykorzystując ten sam warsztat) lub zaproponować prowadzącemu własny oryginalny problem fizyczny:

### Dział I: Mechanika klasyczna, więzy i dynamika nieliniowa (Wykłady 001–004)

1. **Wahadło Kapicy — dynamiczna stabilizacja odwróconego wahadła** *(pokazane w [`starter_pipeline.py`](./starter_pipeline.py); rozszerz o portrety fazowe oraz mapę stabilności w płaszczyźnie parametrów $(a/\ell, \omega/\omega_0)$)*.
2. **Koralik na obracającej się paraboloidzie lub elipsoidzie obrotowej z więzami:**
   * Sformułuj lagranżjan $L(\rho, \varphi, \dot{\rho}, \dot{\varphi})$ dla cząstki na powierzchni $z = \alpha \rho^2$ obracającej się z prędkością kątową $\Omega$ (lub stacjonarnej z niezerowym momentem pędu $p_\varphi$), wyznacz siłę reakcji normalnej $\lambda$ metodą mnożników Lagrange'a i zbadaj stabilne orbity kołowe oraz drgania radialne.
3. **Ograniczone zagadnienie trzech ciał (punkty libracyjne Lagrange'a $L_1$–$L_5$ oraz orbity trojańskie):**
   * Zapisz lagranżjan cząstki próbnej w obracającym się układzie odniesienia dwóch ciał masywnych ($M_1, M_2$), wyznacz symbolicznie/numerycznie 5 punktów równowagi $L_1$–$L_5$, a następnie użyj skompilowanego solvera RK4 w C do wyznaczenia orbit kijankowych i podkowiastych wokół $L_4, L_5$ oraz weryfikacji **całki Jacobiego**.
4. **Nieliniowy łańcuch Fermiego–Pasty–Ulama–Tsingou (FPUT) i zjawisko powrotu:**
   * Rozszerz układ $N$ sprzężonych oscylatorów ze Spotkania 003 o nieliniowość sześcienną lub czwartego rzędu $V = \sum_i \left[\frac{1}{2}k(\Delta x_i)^2 + \frac{1}{3}\alpha(\Delta x_i)^3\right]$. Wzbudź najniższy mod normalny ($n = 1$) w bibliotece C i śledź energie poszczególnych modów fouriera $E_n(t)$ dla długich czasów, obserwując **nawrót FPUT** zamiast natychmiastowej termalizacji!
5. **Wahadło podwójne na ruchomym wózku (układ sprzężony o 3 stopniach swobody):**
   * Wahadło podwójne zawieszone na wózku o masie $M$ poruszającym się poziomo bez tarcia. Użyj `SymPy` (`LagrangesMethod`), aby wykazać zachowanie całkowitego pędu poziomego $P_x$, wygeneruj solver C dla macierzy masowej $3\times 3$ i porównaj przekroje Poincarégo dla ciężkiego i lekkiego wózka ($M/m \to \infty$ vs. $M/m = 1$).

### Dział II: Szczególna teoria względności i dynamika relatywistyczna (Wykłady 005–006)

6. **Relatywistyczne zagadnienie Keplera — precesja peryhelium ze szczególnej teorii względności:**
   * Dla cząstki relatywistycznej w przyciągającym potencjale kulombowskim/keplerowskim $V(r) = -\kappa / r$, lagranżjan we współrzędnych biegunowych $(r, \varphi)$ ma postać $L = -mc^2\sqrt{1 - (\dot{r}^2 + r^2\dot{\varphi}^2)/c^2} + \kappa/r$. Wyprowadź równania ruchu w `SymPy`, wykaż zachowanie momentu pędu $p_\varphi = \gamma mr^2\dot{\varphi}$ i scałkuj ruch w C, pokazując precesję elipsy o kąt $\Delta\varphi = 2\pi\left(\frac{1}{\sqrt{1 - \kappa^2/(p_\varphi c)^2}} - 1\right)$ na jeden obieg!
7. **Relatywistyczny oscylator harmoniczny — zależność okresu drgań od amplitudy:**
   * Sformułuj $L = -mc^2\sqrt{1 - \dot{x}^2/c^2} - \frac{1}{2}kx^2$, wyznacz relatywistyczny hamiltonian $H = \sqrt{m^2c^4 + p^2c^2} + \frac{1}{2}kx^2 = E$, narysuj relatywistyczne i klasyczne portrety fazowe oraz zbadaj wzrost okresu $T(E)$, gdy maksymalna prędkość zbliża się do $c$.
8. **Relatywistyczne rozpraszanie Comptona i kinematyka rozpadu dwuciałowego (Wykład 006, Slajdy 19–22):**
   * Wykorzystaj algebrę czterowektorów w `SymPy` ($p^\mu p_\mu = m^2c^2$) do wyprowadzenia przesunięcia komptonowskiego $\Delta\lambda = \frac{h}{mc}(1 - \cos\theta)$ oraz relatywistycznego efektu reflektora (Wykład 006, Slajdy 12–13), a następnie zasymuluj w C + `Matplotlib` rozkład kątowy produktów rozpadu wiązki relatywistycznej $M \to m_1 + m_2$.
9. **Cząstka relatywistyczna w elektromagnetycznej fali stojącej (pułapka ponderomotoryczna):**
   * Scałkuj w C trójwymiarowe relatywistyczne równania Lorentza dla cząstki w polu $\mathbf{E} = E_0\cos(kz)\cos(\omega t)\hat{\mathbf{x}}$, $\mathbf{B} = (E_0/c)\sin(kz)\sin(\omega t)\hat{\mathbf{y}}$, wizualizując relatywistyczny ruch ósemkowy oraz pułapkowanie ponderomotoryczne w węzłach fali.
10. **Precesja Thomasa i składanie nierównoległych pchnięć Lorentza (Wykłady 005–006):**
    * Wykaż symbolicznie w `SymPy`, że złożenie dwóch nierównoległych pchnięć Lorentza $\Lambda(\mathbf{v}_2)\Lambda(\mathbf{v}_1)$ nie jest czystym pchnięciem, lecz zawiera przestrzenny obrót Wignera, oraz scałkuj numerycznie w C precesję układu współporuszającego się po relatywistycznej orbicie kołowej.

### Dział III: Elektrodynamika klasyczna, układy spinowe na sieci i model Isinga (Wykład 009 oraz Spotkania 004–005)

11. **Frustracja geometryczna w antyferromagnetycznym modelu Isinga 2D na sieci trójkątnej:**
    * Na sieci trójkątnej (liczba koordynacyjna $z = 6$) oddziaływania antyferromagnetyczne ($J < 0$) nie mogą być jednocześnie zaspokojone na każdym elementarnym trójkącie (**frustracja geometryczna**). Wyprowadź równania średniego pola i degenerację stanu podstawowego w `SymPy`, zaimplementuj bibliotekę Monte Carlo w języku C dla sieci trójkątnej (rozszerzenie `ising_c.c`) i wyznacz plateau namagnesowania ($m = 1/3$ — faza ferrimagnetyczna!) w zewnętrznym polu magnetycznym $h$.
12. **Trójwymiarowy model Isinga na sieci regularnej (3D Simple Cubic) — temperatura krytyczna i klasa uniwersalności w C:**
    * Rozszerz dwuwymiarową skompilowaną bibliotekę C z algorytmami Metropolisa i Wolffa ([`../005/solver/ising_c.c`](../005/solver/ising_c.c)) na trójwymiarową sieć sześcienną $L \times L \times L$ ($z = 6$). Porównaj temperaturę krytyczną z symulacji 3D ($k_B T_c^{3\text{D}}/J \approx 4.5115$) oraz wykładniki krytyczne ($\beta \approx 0.326, \gamma \approx 1.237$) z przewidywaniem trójwymiarowej teorii średniego pola ($k_B T_c^{\text{MF}}/J = 6, \beta_{\text{MF}} = 1/2$) wyprowadzonym w `SymPy`.
13. **Model Blume–Capela o spinie $S=1$ ($s_i \in \{-1, 0, +1\}$) i punkt trójkrytyczny:**
    * Uogólnij model Isinga do zmiennych spinowych o trzech stanach z rozszczepieniem pola krystalicznego $\Delta$: $\mathcal{H} = -J\sum_{\langle i,j \rangle} s_i s_j + \Delta\sum_i s_i^2 - h\sum_i s_i$. Wyprowadź w `SymPy` wariacyjne rozwinięcie Landaua, aby zlokalizować **punkt trójkrytyczny** $(\Delta_t, T_t)$ oddzielający przejścia fazowe ciągłe (drugiego rodzaju) od nieciągłych (pierwszego rodzaju), i zweryfikuj diagram fazowy za pomocą skompilowanego solvera Monte Carlo w C.
14. **Pułapka Penninga — trójwymiarowe uwięzienie w kwadrupolowym polu elektrostatycznym i jednorodnym polu magnetycznym (Wykład 009):**
    * Połącz kwadrupolowy potencjał elektrostatyczny $\Phi(\rho, z) = \frac{V_0}{2d^2}\left(z^2 - \frac{1}{2}\rho^2\right)$ (spełniający równanie Laplace'a $\nabla^2\Phi = 0$) z jednorodnym osiowym polem magnetycznym $\mathbf{B} = B_0\hat{\mathbf{z}}$ ($A_\varphi = \frac{1}{2}\rho B_0$). Wyprowadź równania ruchu we współrzędnych cylindrycznych w `SymPy`, scałkuj je w C i rozłóż trajektorię 3D na trzy charakterystyczne mody własne: **cyklotronowy**, **osiowy** oraz **magnetronowy**!
15. **Dynamika wymiany spinów Kawasakiego i separacja faz w stopie dwuskładnikowym (model Isinga z zachowanym parametrem porządku):**
    * Korzystając z izomorfizmu gazu sieciowego / stopu dwuskładnikowego wyprowadzonego na Spotkaniu 004 ($n_i = (1 + s_i)/2$), zaimplementuj w C **dynamikę wymiany sąsiednich spinów Kawasakiego** (zachowującą całkowite namagnesowanie $\sum_i s_i = \text{const.}$), przeprowadź gwałtowne schłodzenie (quenching) układu z $T > T_c$ do $T < T_c$ i zmierz potęgowe prawo rozrostu domen $R(t) \propto t^{1/3}$ (prawo Lifshitza–Slyozova)!
