# Blok 2. ćwiczenie 2. 5. - Interpretacja raportu zbiorczego MultiQC

## 1. Odsetki odczytów, które przeszły filtry fastp ze względu na próbkę:
- HBR_1: 98.7%
- HBR_2: 98.5%
- HBR_3: 99.1%
- UHR_1: 98.3%
- UHR_2: 98.2%
- UHR_3: 97.7%

Najwięcej odczytów straciła próbka UHR_3 (2.3%). Główną przyczyną utracenia tych odczytów była zbyt krótka długość (2.2% z utraconych odczytów). 0.1% z utraconych odczytów zostało odrzuconych ze względu na zbyt niską jakość.

## 2. Zawartość adapterów w odczytach
W danych obecne były tylko śladowe ilości adaptorów (0-0.13%), zatem krzywa na wykresie cały czas podążała blisko zera. Po przycinaniu odczytów wykres nie zmienił się istotne z powodu poprzednio już nikłej zawartości adaptorów.

## 3. Zmiana rozkładu długości odczytów po trimmingu
Po przycinaniu wykres obrazujący rozkład długości odczytów uległ wydłużeniu z wcześniejszej, "trójkątnej" formy, która wynikała z jednolitej długości wszystkich odczytów (100 bp). Po przycinaniu wiele sekwencji uległo skróceniu, przez co na wykresie powstał lewy ogon rozkładu; krzywa bliska zeru, która odpowiada długościom mniejszym od 100 bp. Przechodzi ona później w pik, który obrazuje najczęściej występujące długości, które jednocześnie są bliskie długości 100 bp.

## 4. Odstępstwa i różnice między próbkami
Wśród próbek nie ma wyraźnych przypadków odstających. Próbki UHR i HBR wykazują zbliżone wartości metryk jakościowych odczytów.

## 5. Przydatność odczytów do mapowania do referencji
Dane nadają się do mapowania ze względu na ogólną wysoką jakość odczytów, ich zachowaną długość, czystość od adapterów i nikłą zawartość oznaczeń typu N oraz ogólną zgodność wyników.