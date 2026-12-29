Poniższa tabela przedstawia poszczególne statystyki przyrównań każdej z próbek:

| Próbka | % overall alignment | % properly paired |
|--------|---------------------|-------------------|
| HBR_1  |        99.92%       |       99.86%      |
| HBR_2  |        99.92%       |       99.87%      |
| HBR_3  |        99.92%       |       99.87%      |
| UHR_1  |        99.89%       |       99.64%      |
| UHR_2  |        99.90%       |       99.70%      |
| UHR_3  |        99.90%       |       99.68%      |

Każda z próbek uzyskała wysoki procent mapowania odczytów (99,89–99,92%) oraz poprawnie sparowanych odczytów (99,64–99,87%). Na podstawie wyników nie można stwierdzić, że obecne są próbki odstające.  
Zauważalną w powyższej tabeli tendencją jest fakt, że próbki HBR uzyskały minimalnie wyższe procenty ze względu na obie statystyki niż próbki UHR. W ogólnym rozrachunku, wyniki prezentują jednak podobną jakość.

---

**Wizualizacja plików BAM dla próber HBR_1 i UHR_1 pod względem pokrycia z genem LRP5L**:

![alt text](image-1.png)

- W przypadku obu próbek występują pojedyncze zasady azotowe odbiegające od referencji
- Próbka UHR_1 prezentuje znacznie wyższe pokrycie z tym genem niż próbka HBR_1, co objawia się wyższym zagęszczeniem pokrywających się z referencją prostokątów
- W obu przypadkach zauważalne są obecne połączenia splicingowe; 2 w HBR_1 oraz 4 w UHR_1
- Na ścieżce genu w referencji zauważalne są 6 eksonów i 5 intronów

---

**Porównanie wyników mapowania między HISAT2 a STAR**

### % properly paired
| Próbka |        STAR         |       HISAT2      |
|--------|---------------------|-------------------|
| HBR_1  |        100%       |       99.86%      |
| HBR_2  |        100%       |       99.87%      |
| HBR_3  |        100%       |       99.87%      |
| UHR_1  |        100%       |       99.64%      |
| UHR_2  |        100%       |       99.70%      |
| UHR_3  |        100%       |       99.68%      |

Oba algorytmy wykazują bardzo wysokie odsetki poprawnie sparowanych odczytów. Program STAR uzyskał tą samą wartość 100% properly paired w przypadku każdej próbki, podczas gdy program HISAT2 uzyskał wartości wahające się od 99,64% do 99,87%. Można zatem stwierdzić, że oba programy uzyskały bardzo dobre wyniki pod względem prawidłowego parowania odczytów, co może wskazywać na wysoką jakość analizowanych bibliotek.