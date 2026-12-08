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
   * Skompiluj główny solver numeryczny (RK4, Velocity Verlet, relatywistyczny algorytm Borisa lub relaksację PDE) do biblioteki współdzielonej (`.so`) przy użyciu `gcc -O3 -shared -fPIC` (lub [`CSharedLibraryCompiler`](../002/ccompiler.py)), wywołaj go z poziomu Pythona przez `ctypes` i zamieść w raporcie pomiar przyspieszenia względem `SciPy`.
4. **Wizualizacja naukowa i analiza fizyczna (`Matplotlib` — Spotkania 001–005):**
   * Przygotuj czytelne, poprawnie opisane wykresy (portrety fazowe, przekroje Poincarégo, trajektorie 3D, potencjały efektywne, rozkłady pól wektorowych oraz błędy zachowania całek ruchu) i zinterpretuj zaobserwowane zjawiska fizyczne.

### Szablon startowy
Uruchom skrypt [`starter_pipeline.py`](./starter_pipeline.py), aby zobaczyć kompletny przykład łączący wszystkie cztery kroki dla **wahadła Kapicy (dynamicznej stabilizacji odwróconego wahadła przez drgania punktu zawieszenia)**:
```bash
python3 starter_pipeline.py --no-show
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

## 4. Proponowane oryginalne tematy projektowe (15 modeli z wykładów)

Możesz wybrać jeden z **15 poniższych tematów** (każdy wynika bezpośrednio z Wykładów 001–010 i wykracza poza ćwiczenia z zajęć) lub zaproponować prowadzącemu własny problem fizyczny:

### Dział I: Mechanika klasyczna, więzy i dynamika nieliniowa (Wykłady 001–004)

1. **Wahadło Kapicy — dynamiczna stabilizacja odwróconego wahadła** *(pokazane w [`starter_pipeline.py`](./starter_pipeline.py); rozszerz o portrety fazowe oraz mapę stabilności w płaszczyźnie $(a/\ell, \omega/\omega_0)$; **Zastosowanie przemysłowe:** aktywne tłumienie drgań i dynamiczne pułapki jonowe Paula)*.
2. **Koralik na obracającej się paraboloidzie lub elipsoidzie obrotowej z więzami:**
   * Sformułuj lagranżjan $L(\rho, \varphi, \dot{\rho}, \dot{\varphi})$ dla cząstki na powierzchni $z = \alpha \rho^2$ obracającej się z prędkością kątową $\Omega$, wyznacz siłę reakcji normalnej $\lambda$ metodą mnożników Lagrange'a i zbadaj stabilne orbity kołowe (**Zastosowanie przemysłowe:** wirówki przemysłowe i teleskopy ze zwierciadłem cieczowym).
3. **Ograniczone zagadnienie trzech ciał (punkty libracyjne Lagrange'a $L_1$–$L_5$ oraz orbity trojańskie):**
   * Zapisz lagranżjan cząstki próbnej w obracającym się układzie dwóch mas głównych ($M_1, M_2$), wyznacz punkty równowagi $L_1$–$L_5$, a następnie użyj skompilowanego solvera RK4 w C do wyznaczenia orbit wokół $L_4, L_5$ oraz weryfikacji **całki Jacobiego** (**Zastosowanie przemysłowe:** planowanie misji kosmicznych w punktach libracyjnych, np. teleskopy JWST i ESA Euclid w punkcie $L_2$).
4. **Nieliniowy łańcuch Fermiego–Pasty–Ulama–Tsingou (FPUT) i zjawisko powrotu:**
   * Rozszerz układ $N$ sprzężonych oscylatorów ze Spotkania 003 o nieliniowość $V = \sum_i \left[\frac{1}{2}k(\Delta x_i)^2 + \frac{1}{3}\alpha(\Delta x_i)^3\right]$. Wzbudź mod podstawowy ($n = 1$) w C i śledź energie modów Fouriera $E_n(t)$ dla długich czasów, obserwując **nawrót FPUT** (**Zastosowanie przemysłowe:** nieliniowe falowody akustyczne i metamateriały mechaniczne).
5. **Wahadło podwójne na ruchomym wózku (układ sprzężony o 3 stopniach swobody):**
   * Użyj `SymPy` (`LagrangesMethod`), aby wykazać zachowanie całkowitego pędu poziomego $P_x$, rozwiąż macierz masową $3\times 3$ w C i porównaj przekroje Poincarégo dla ciężkiego oraz lekkiego wózka (**Zastosowanie przemysłowe:** robotyka układów niedowzbudzonych, tłumienie wahania ładunku suwnic portowych i równowaga robotów kroczących).

### Dział II: Szczególna teoria względności i dynamika relatywistyczna (Wykłady 005–006)

6. **Relatywistyczne zagadnienie Keplera/Coulomba — precesja peryhelium ze STW (Wykład 002 Slajd 10 i Wykład 006 Slajd 14):**
   * Dla $L = -mc^2\sqrt{1 - (\dot{r}^2 + r^2\dot{\varphi}^2)/c^2} + \kappa/r$ wyprowadź równania ruchu w `SymPy`, wykaż zachowanie $p_\varphi = \gamma mr^2\dot{\varphi}$ i scałkuj orbity rozetowe w C, weryfikując kąt precesji $\Delta\varphi = 2\pi\left(\frac{1}{\sqrt{1 - \kappa^2/(p_\varphi c)^2}} - 1\right)$ (**Zastosowanie przemysłowe:** relatywistyczna chemia kwantowa ciężkich pierwiastków w bateriach i katalizatorach oraz poprawki orbitalne GNSS).
7. **Relatywistyczny oscylator harmoniczny oraz bezwładność podłużna i poprzeczna (Wykład 006, Slajdy 14–18):**
   * Sformułuj $L = -mc^2\sqrt{1 - \dot{x}^2/c^2} - \frac{1}{2}kx^2$, wyznacz hamiltonian $H = \sqrt{m^2c^4 + p^2c^2} + \frac{1}{2}kx^2 = E$, porównaj portrety fazowe ze wzorem klasycznym i zmierz w C wzrost okresu $T(E)$ przy $v_{\max} \to c$ (**Zastosowanie przemysłowe:** kompaktowe medyczne akceleratory liniowe do radioterapii onkologicznej).
8. **Relatywistyczne rozpraszanie Comptona i kinematyka rozpadu dwuciałowego w locie (Wykład 006, Slajdy 12–13, 19–22):**
   * Wyprowadź w `SymPy` energie rozpadu $\pi^+ \to \mu^+\nu_\mu$ oraz przesunięcie Comptona $\Delta\lambda = \frac{h}{mc}(1 - \cos\theta)$, a następnie skompiluj bibliotekę transformacji czterowektorów w C wyznaczającą rozkłady kątowe i energetyczne w układzie laboratoryjnym (**Zastosowanie przemysłowe:** tomografy medyczne PET, kamery komptonowskie oraz mionowa tomografia wielkich pieców hutniczych).
9. **Cząstka relatywistyczna w elektromagnetycznej fali stojącej (pułapka ponderomotoryczna):**
   * Scałkuj w C trójwymiarowe równania Lorentza/Borisa w fali stojącej $\mathbf{E} = E_0\cos(kz)\cos(\omega t)\hat{\mathbf{x}}$, $\mathbf{B} = (E_0/c)\sin(kz)\sin(\omega t)\hat{\mathbf{y}}$, badając ruch ósemkowy i pułapkowanie w węzłach fali (**Zastosowanie przemysłowe:** laserowe akceleratory plazmowe i pułapki optyczne).
10. **Przepływ fazowy Hamiltona i bezpośrednia weryfikacja twierdzenia Liouville'a (Wykład 003 Slajd 15 i Wykład 004 Slajd 6):**
    * Wykaż w `SymPy`, że $\partial_q \dot{q} + \partial_p \dot{p} = 0$ zachodzi nawet dla jawnie zależnego od czasu hamiltonianu $H(q, p, t)$, a następnie skompiluj w C symplektyczny integrator ewoluujący wielokąt 2000 punktów na płaszczyźnie fazowej i zmierz zachowanie pola powierzchni wzorem Gaussa (shoelace) (**Zastosowanie przemysłowe:** symplektyczne silniki fizyczne robotyki oraz optyka wiązek jonowych).

### Dział III: Elektrodynamika klasyczna, pola statyczne, fale i promieniowanie (Wykłady 009–010)

11. **Prawo Biota–Savarta i cewki Helmholtza — projektowanie jednorodnego pola magnetycznego (Wykład 010, Slajd 7):**
    * Wyprowadź w `SymPy` pole na osi pętli kołowej $B_z(z) = \frac{\mu_0 I R^2}{2(R^2 + z^2)^{3/2}}$, udowodnij, że warunek $B_z'(0) = B_z''(0) = 0$ wymusza rozstaw cewek $d = R$, oraz skompiluj bibliotekę C całkowania Biota–Savarta 3D wyznaczającą linie pola i obszar jednorodności `1%` dla układu Helmholtza i anty-Helmholtza (**Zastosowanie przemysłowe:** klatki kompensacji pola dla komputerów kwantowych na jonach/atomach neutralnych, stanowiska testowe satelitów CubeSat oraz cewki MRI).
12. **Dwuwymiarowe równanie Poissona ($\nabla^2\phi = -\rho/\epsilon_0$) dla elektrod kondensatora i pułapek jonowych (Wykład 009 Slajd 14 i Wykład 010 Slajdy 5–6):**
    * Wyprowadź rozwinięcia multipolowe w `SymPy`, zbuduj prototyp solvera brzegowego Dirichleta/Neumanna w `SciPy` oraz skompiluj szybki solver relaksacyjny Gaussa–Seidla / SOR w języku C dla skończonego kondensatora płaskiego lub elektrod kwadrupolowych w ekranowanej obudowie, rysując ekwipotencjały i linie $\mathbf{E} = -\nabla\phi$ (**Zastosowanie przemysłowe:** powierzchniowe pułapki jonowe w procesorach kwantowych, symulatory tranzystorów TCAD oraz pojemnościowe skóry dotykowe robotów).
13. **Cząstka naładowana we współrzędnych cylindrycznych — osiowosymetryczne zwierciadło magnetyczne (Wykład 002 Slajd 8 i Wykład 009 Slajdy 3, 12):**
    * Zapisz w `SymPy` lagranżjan $L(\rho, \varphi, z, \dot{\rho}, \dot{\varphi}, \dot{z})$ dla potencjału $A_\varphi(\rho, z)$, wykaż zachowanie momentu pędu $p_\varphi = m\rho^2\dot{\varphi} + q\rho A_\varphi$ i skompiluj solver C wyznaczający granicę stożka strat w butelce magnetycznej (**Zastosowanie przemysłowe:** satelitarne silniki Halla i jonowe, ochrona elektroniki przed pasami Van Allena oraz reaktory fuzyjne ze zwierciadłem HTS).
14. **Pułapka Penninga — trójwymiarowe uwięzienie kwadrupolowo-magnetyczne (Wykład 009):**
    * Połącz potencjał kwadrupolowy $\phi(\rho, z) = \frac{V_0}{2d^2}\left(z^2 - \frac{1}{2}\rho^2\right)$ ($\nabla^2\phi = 0$) ze stałym polem $\mathbf{B} = B_0\hat{\mathbf{z}}$ ($A_\varphi = \frac{1}{2}\rho B_0$). Wyprowadź równania ruchu w `SymPy`, scałkuj je w C i rozłóż trajektorię 3D na mody **cyklotronowy**, **osiowy** i **magnetronowy** (**Zastosowanie przemysłowe:** kubity jonowe oraz ultradokładna spektrometria mas FT-ICR w farmacji).
15. **Potencjały opóźnione Liénarda–Wiecherta, stożek promieniowania synchrotronowego lub relatywistyczny żagiel świetlny (Wykład 010, Slajdy 10–16):**
    * Do wyboru: *(a)* skompilowanie w C dwuwymiarowego solvera czasu opóźnionego $c(t - t_r) = |\mathbf{r} - \mathbf{r}_q(t_r)|$ do wizualizacji fali załamania pola wyhamowanego ładunku oraz stożka synchrotronowego $\sim 1/\gamma$ (**Zastosowanie przemysłowe:** przemysłowe lampy rentgenowskie NDT/CT oraz linie pomiarowe synchrotronu **SOLARIS** w Krakowie); albo *(b)* połączenie ciśnienia promieniowania $2\langle S\rangle/c$ z relatywistycznym efektem Dopplera w C do symulacji rozpędzania żagla laserowego (**Zastosowanie przemysłowe:** żagle słoneczne i poprawki orbit satelitów GPS/Galileo).

---

## 5. Praktyczna lista kontrolna realizacji projektu w 5 krokach

Aby sprawnie zrealizować projekt i przygotować raport, wykonaj kolejno pięć poniższych kroków:

1. **Krok 1 — Wybór modelu i ustalenie jednostek bezwymiarowych (15 min):**
   * Wybierz jeden temat z Sekcji 4 (lub uzgodnij własny z prowadzącym) i przyjmij wygodne jednostki bezwymiarowe (np. $m = 1, g = 1, \ell = 1$ albo $m = 1, q = 1, c = 1, B_0 = 1$).
2. **Krok 2 — Skrypt wyprowadzenia symbolicznego w `SymPy` (~30–50 linii):**
   * Wyprowadź równania ruchu lub relacje polowe w `SymPy`, wypisz co najmniej jedną całkę ruchu (energię $E$, pęd kanoniczny $p_\varphi / P_x$ lub niezmiennik pola) albo analityczny przypadek graniczny.
3. **Krok 3 — Pojedyncze rozwiązanie referencyjne w `SciPy` (~30 linii):**
   * Rozwiąż jedną trajektorię lub zgrubną siatkę za pomocą `scipy.integrate.solve_ivp` (`DOP853`, `rtol=1e-9`) lub `scipy.sparse.linalg.spsolve` i sprawdź zachowanie całki ruchu (`< 1e-8`).
4. **Krok 4 — Przeniesienie głównej pętli do skompilowanej biblioteki C (`gcc -O3 -shared -fPIC` + `ctypes`):**
   * Użyj klasy [`CSharedLibraryCompiler`](../002/ccompiler.py) do kompilacji pliku `.c` do `.so`, potwierdź zgodność wyniku C z `SciPy` dla tych samych warunków początkowych i zmierz czasy wykonania `time.perf_counter()` do tabeli w raporcie.
5. **Krok 5 — Wygenerowanie 2–4 wykresów i uzupełnienie szablonu raportu:**
   * Zapisz czytelne wykresy (`dpi=160`, podpisane osie z jednostkami, legenda, siatka), skopiuj [`report_template_pl.md`](./report_template_pl.md) lub [`report_template_en.md`](./report_template_en.md), wypełnij pięć sekcji i przed wysłaniem sprawdź wykonanie z czystego terminala:
     ```bash
     python3 twoj_skrypt_projektowy.py --no-show
     ```
