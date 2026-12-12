# Dziennik przebiegu pracy - Analiza transkryptomu

## Blok 1.

### Vagrant + Virtualbox
W celu obsługi jednorodnie skonfigurowanego systemu w grupie zainstalowano program vagrant, który jest wrapperem dla aplikacji VirtualBox. Następnie ze wspólnego repozytorium pobrano obraz dla Ubuntu 24, następnie zainstalowano i skonfigurowano przez Vagrant.

### Narzędzia powłoki bash
W przygotowanym środowisku przystąpiono do testowania głównych poleceń systemowych związanych z tworzeniem, procesowaniem i edycją plików, jak head, tail, awk, grep, mkdir, rmdir, rm.

Utworzono przykładowy katalog projektowy demo i napisano skrypt `lista_katalogow.sh` wypisujący ścieżki wszystkich katalogów projektu demo (dostępny w `blok1/skrypty`)

Na testowym pliku .tsv, opisującym zliczenia genów o różnych biotypach, pochodzących z kilku choromosomów:
- wypisano nazwy genów o biotypie `lncRNA` potokiem `grep lncRNA geny.tsv | cut -f1` (LINC0001,
LINC0002)
- określono liczebności genów pochodzących z każdego chromosomu potokiem `tail -n +2 geny.tsv | cut -f 2 | sort | uniq -c` (1 z chr21, 4 z chr22, 1 z chr7)
- wypisano gen o najmniejszej niezerowej liczbie zliczeń poprzez zastosowanie `awk -F'\t' 'NR == 1 || $4 >= 1' geny.tsv | tail -n +2 | sort -t$'\t' -k4,4nr | tail -n1` (awk w celu filtrowania kolumny liczeń, by były większe od 0, następnie pominięcie nagłówka pliku w `tail`, sortowanie po wartościach zliczeń i wyodrębnienie ostatniego genu w tym układzie) (LINC0001	chr22	lncRNA	12)
- policzono sumę zliczeń protein coding, używając programu awk:  
`awk -F'\t' 'NR > 1 && $3=="protein_coding" { s += $4 } END { print "suma:", s }' geny.tsv` (tzn. suma czwartej kolumny tam gdzie biotyp to `protein_coding`) (suma: 11580)

### Tworzenie środowisk conda
Z pliku `qc-env.yml` utworzono środowisko conda z programami do kontroli jakości odczytów sekwencjonowania. Zweryfikowano wersje zainstalowanych w tym środowisku pakietów narzędzi bioinformatycznych.

Utworzono plik qc-from-history.yml (dostępny w `blok1/skrypty`), zawierający zainstalowane pakiety i kanały predefiniowanego wcześniej środowiska `qc`.

Porównano również wyeksportowany plik YAML z oryginalnym, i stwierdzono w nim brak obecnego w oryginale kanału `conda-forge`, poza tym zainstalowane pakiety były jednakowe. Plik porównano również z pełną listą pakietów środowiska (`mamba env export -n qc | wc -l`). Wskazuje on na obecność 149 zainstalowanych pakietów, podczas gdy pliki `qc-env.yml` i `qc-from-history.yml` pokazują tylko 3 programy (fastqc, multiqc, fastp).

Napisano plik YAML określający środowisko `seqkit` z programem seqkit w wersji 2 oraz przetestowano działanie programu seqkit na testowym pliku `mini.fq` używając komendy `seqkit stats`.

### Status dostępu do BEM2
Klaster obliczeniowy działa i możliwy jest do niego dostęp przez ssh.

## Blok 2.

### Pobranie zbioru uczącego sekwencjonowania tkanek ludzkich (ćwiczenie 2. 1.)
Z Classroom pobrano archiwum .zip z danymi. W folderze wspólnym z maszyną wirtualną utworzono katalog `dane`, gdzie umieszczono ww. plik i zweryfikowano jego widoczność.

Zawartość archiwum wyświetlono komendą `unzip -l sample_data.zip` a następnie wypakowano i zmieniono nazwę otrzymanego folderu na `uhr_hbr`.

W celu sprawdzenia integralności pobranego archiwum, porównano jego sumę MD5 z tą zamieszczoną na Classroom, stwierdzając ich identyczność. Otrzymana suma MD5:  
    
    e7b37e5bb577dfa668be43f44a3419e3  sample_data.zip

Dla rozpakowanego archiwum oszacowano wielkości katalogu z odczytami (`reads`) na 114 MiB oraz katalogu z genomami referencyjnymi (`refs`) na 76 MiB, stosując komendę `du -sh`, znajdując się w odpowiednich katalogach. Jeden plik FASTQ w katalogu `reads` zajmuje średnio 6.5 MiB.

### Weryfikacja plików FASTQ (ćwiczenie 2. 2.)
(1. ) Określono liczbę odczytów w każdym z plików FASTQ. Zastosowano w tym celu podliczanie liczby wierszy w każdym pliku dzielone na 4 (gdyż w plikui FASTQ jeden rekord obejmuje 4 wiersze). W pętli iterowano po wszystkich plikach FASTQ w katalogu `reads`;
    
```bash
for f in *.fq.gz
do
    n=$(zcat "$f" | wc -l)
    echo -e "$f\t$(( n / 4 ))"
done
```
---

(2. ) Następnie zliczono unikalne długości odczytów w poszczególnych plikach. W tym celu określono długości każdej sekwencji w pojedynczym pliku, posortowano ze względu na wartość oraz wyodrębniono unikalne liczebności odczytów w pliku. Tę czynność powtórzono dla każdego pliku FASTQ w katalogu `reads` w formie pętli for;

```bash
for f in *.fq.gz
do
    echo "$f: "
    zcat "$f" | awk 'NR % 4 == 2 { print length($0) }' \
    | sort -n | uniq -c
    echo "-----------------------"
done
```
Po takim podliczeniu otrzymano jednakowe długości dla wszystkich odczytów we wszystkich plikach (100 bp).

---

(3. ) Dla próbki UHR_1 sprawdzono zgodność identyfikatorów par. Porównanie polegało na usunięciu końcówek "/1" i "/2" z końców nagłówków korespondujących odczytów (funkcja `nazwy`), a następnie sprawdzeniu identyczności takich ciągów znakowych między nagłówkami z pliku R1 i R2;
```bash
nazwy() {
zcat "$1" | awk 'NR % 4 == 1 { sub(/\/[12]$/, "", $1); print $1 }'
}

paste <(nazwy UHR_1_R1.fq.gz) <(nazwy UHR_1_R2.fq.gz) | awk '$1 != $2' | head
```
Powyższe porównanie nie zwróciło na standardowym wyjściu żadnych nagłówków co oznacza, że wszystkie identyfikatory par są ze sobą zgodne dla tej próbki.

---

(4. ) Określono długość chromosomu 22. (jeden z plików referencyjnych) za pomocą komendy dla programu awk na pliku 22.fa w katalogu `dane`:

```bash
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next }
{ len += length($0) }
END { print id, len }' 22.fa
```
Otrzymana długość wyniosła 50818468 bp.  

Dla tego samego chromosomu wyznaczono liczbę par zasad niezidentyfikowanych (N). Usunięto w tym celu wszystkie znaki poza literą N/n i zliczono pozostałe wystąpienia N:
```bash
grep -v '>' 22.fa | tr -cd 'Nn' | wc -c
```
Otrzymana liczebność wyniosła 11658691. Litery N stanowią więc 22.94% chromosomu referencyjnego.

---
(5. ) W ten sam sposób wyznaczono zakres długości transkryptów dla referencji `ERCC92.fa`. Wartości posortowano rosnąco, by określić ich zakres:
```bash
awk '/^>/ { if (id) print id, len; id = substr($1, 2); len = 0; next }
{ len += length($0) }
END { print id, len }' ERCC92.fa | sort -k2,2n
```
Długości transkryptów w referencji ERCC92 wahają się od 273 do 2022 bp.

---
(6. ) Dla referencji `22.gtf` zliczono występujące w niej geny (unikalne `gene_id` z pliku GTF):
```bash
grep -o 'gene_id "[^"]*"' 22.gtf | sort -u | wc -l
```
Obecnych jest w niej 1372 genów. Dla każdej kategorii genów zliczono ich wystąpienia, wyodrębniając unikalne nazwy dla pola `gene_type` w pliku GTF:
```bash
awk -F'\t' '$3 == "gene"' 22.gtf \
| grep -o 'gene_type "[^"]*"' | sort | uniq -c | sort -k1,1nr | head
```
Na tej podstawie wyróżniono 3 najliczniejsze grupy genów: `protein_coding` (438), `lincRNA` (167) oraz `processed_pseudogene` (155).

---
(7. ) Porównano również pliki anotacyjne GTF dla chromosomu 22. oraz transkryptów ERCC92, wyświetlając ich pola oraz zliczając występujące typy cech anotacyjnych:
```bash
head -n 3 22.gtf
cut -f 3 22.gtf | sort | uniq -c

head -n 3 ERCC92.gtf
cut -f 3 ERCC92.gtf | sort | uniq -c
```
W przypadku ERCC92 zaobserwowano tylko jeden typ anotacyjny `exon`, podczas gdy dla chromosomu 22. opisane są sekwencje kodujące, regiony UTR, eksony, geny, kodony START i STOP, transkrypty i miejsca kodowania selenocysteiny.  

Różnica ta wynika z faktu, że w przypadku chromosomu 22. opisywane są rzeczywiste odcinki genomu, uwzględniające złożoną budowę genów, obejmującą m. in. introny i eksony oraz transkrypty niekodujące. ERCC92 to zestaw syntetycznych transkryptów, każdy będący ciągłą sekwencją, zatem jedna kategoria `exon` jest wystarczająca do ich opisu.


### Obliczanie jakości Phred (ćwiczenie 2. 3.)
(1. ) Określenie wartości Phred kodowanoych przez znaki **F**, **:** i **,**.
```bash
printf '%d\n' "'F"
# 70, zatem Q = 70 - 33 = 37

printf '%d\n' "':"
# 58, zatem Q = 58 - 33 = 25

printf '%d\n' "',"
# 44, zatem Q = 44 - 33 = 11
```

(2. ) Aby obliczyć jaka liczba odczytów spośród pierwszych 1000 w pliku `HBR_1_R1.fq.gz` ma wartość Phred score mniejszą od 30, napisano skrypt, który wypisuje tylko odczyty, których średnia jakość Q jest niższa niż 30. Wynik ten jest następnie zliczany wierszami, zwracając liczbę odczytów z jakością poniżej 30.
```bash
zcat HBR_1_R1.fq.gz | head -n 4000 | awk '
BEGIN { for (i = 33; i < 127; i++) kod[sprintf("%c", i)] = i }
NR % 4 == 0 {
s = 0
for (j = 1; j <= length($0); j++) s += kod[substr($0, j, 1)] - 33
if (s / length($0) < 30)
    printf "odczyt %d: średnie Q = %.1f\n", NR / 4, s / length($0)
}' | wc -l
```
Otrzymany wynik to 33, zatem taka liczba odczytów spośród pierwszych 1000 ma średnią wartość Phred mniejszą od 30.

(3. ) W tym samym pliku FASTQ zliczono wystąpienia każdego ze znaków jakości w pierwszym 1000 odczytów. Wybrano w tym celu co 4. wiersz, rozdzielono ich znaki komendą `fold`, posortowano  i zliczono unikalne wystąpienia, układając je malejąco ze względu na liczbę wystąpień.

```bash
zcat HBR_1_R1.fq.gz | head -n 4000 | awk 'NR % 4 == 0' | fold -w 1 | sort | uniq -c | sort -nr
```
Znakiem jakości o największej liczebności (25804) był **J**. Odpowiada on jakości 41:
```bash
printf '%d\n' "'J"
# 74, zatem Q = 74 - 33 = 41
```

### FastQC (ćwiczenie 2. 4.)
Dla surowych odczytów z wszystkich pobranych plików FASTQ przeprowadzono kontrolę jakości w programie FastQC komendą:
```bash
fastqc -t 4 --outdir ~/analiza2026/wyniki/blok2/fastqc_surowe *.fq.gz
```
I zapisano w zdefiniowanym wcześniej katalogu wynikowym dla bloku 2.

(1. , 2.) Po przeprowadzonej analizie wzięto pod uwagę raporty dla próbki HBR_1 (raporty dla plików R1 i R2). W obu przypadkach zidentyfikowano po 3 kategorie z ostrzeżeniem:
- "Per sequence GC content" - ostre piki i odchylenia od rozkładu teoretycznego mogą być związane z różnicami w zawartości par GC pomiędzy regionami transkrybowanymi a nietranskrybowanymi genomu oraz różnicami w poziomie ekspresji poszczególnych genów
- "Sequence Duplication Levels" - ostrzeżenie jest oczekiwane, ponieważ wiele genów może mieć wysoki poziom ekspresji, co przejawi się w dużej liczbie kopii takiej samej sekwencji
- "Overrepresented sequences" - geny o bardzo wysokim poziomie ekspresji mogą mieć odwzorowanie w bardzo dużej liczbie odczytów o takiej samej sekwencji, powodując jej nadreprezentację

Oraz jedną kategorię z oznaczeniem nieprawidłowości:
- "Per base sequence content" - wymieszane krzywe z wysokimi wahaniami na odcinku pierwszych 10 bp są oczekiwane ze względu na losowe przyłączani heksamerów podczas syntezy nici.

(3. ) W przypadku profilu jakości odczytów R2 zauważalny jest spadek w końcowym odcinku sekwencji (około 10 ostatnich bp) względem R1. Może to wynikać z faktu, że w technologii Illumina odczyty do R1 sekwencjonowane są jako pierwsze, rozpoczynając od jednego końca nici, a następnie R2 od drugiego jej końca. Przez narastający w czasie cykli sekwencjonowania błąd, jakość odczytów może ulec pogorszeniu, co przejawia się na wykresie jakości dla R2.

### Przycinanie sekewencji (ćwiczenie 2. 5.)
Odczyty z każdego pliku przycięto wg następujących kryterium w programie fastp:
- detekcja adapterów w trybie paired-end
- przycinanie końca odczytu w trybie przesuwającego się okna, którego średnia jakość musi wynieść 20
- poziom Phred określany jako poprawny to 20
- pozostawiane są tylko odczyty o przynajmniej 50 bp.

Przycinanie przeprowadzono w pętli:
```bash
mkdir -p ~/analiza2026/wyniki/blok2/fastp
R=~/analiza2026/dane/uhr_hbr/reads
W=~/analiza2026/wyniki/blok2/fastp
for r1 in $R/*_R1.fq.gz; do
    s=$(basename "$r1" _R1.fq.gz)

    fastp \
    -i "$R/${s}_R1.fq.gz" -I "$R/${s}_R2.fq.gz" \
    -o "$W/${s}_R1.trim.fq.gz" -O "$W/${s}_R2.trim.fq.gz" \
    --detect_adapter_for_pe \
    --cut_tail --cut_mean_quality 20 \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --thread 4 \
    --html "$W/${s}.fastp.html" --json "$W/${s}.fastp.json" \
    --report_title "$s"

done
```
---
Po przycinaniu ponownie przeprowadzono kontrolę jakości. Wyniki dla wszystkich próbek sprzed trimmingu, po oraz statystyki fastp zagregowano w postaci raportu MultiQC:
```bash
mkdir -p ~/analiza2026/wyniki/blok2/fastqc_przyciete
cd ~/analiza2026/wyniki/blok2
fastqc -t 4 -o fastqc_przyciete fastp/*.trim.fq.gz
multiqc -f -d -dd 1 fastqc_surowe fastp fastqc_przyciete \
-o multiqc_wszystko -n multiqc_wszystko.html
```
Interpretacja raportu zbiorczego została zapisana w pliku `wnioski_qc.md` w katalogu `blok2`.

### Automatyzacja procesu kontroli jakości
Opisane kroki zapisanow w formie jednego skryptu (`qc.sh`) dla powłoki bash i umieszczono w katalogu `blok2/skrypty`.