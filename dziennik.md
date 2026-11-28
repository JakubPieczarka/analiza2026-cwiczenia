# Dziennik przebiegu pracy - Analiza transkryptomu

## Blok 1.

### Vagrant + Virtualbox
W celu obsługi jednorodnie skonfigurowanego systemu w grupie zainstalowano program vagrant, który jest wrapperem dla aplikacji VirtualBox. Następnie ze wspólnego repozytorium pobrano obraz dla Ubuntu 24, następnie zainstalowano i skonfigurowano przez Vagrant.

### Narzędzia powłoki bash
W przygotowanym środowisku przystąpiono do testowania głównych poleceń systemowych związanych z tworzeniem, procesowaniem i edycją plików, jak head, tail, awk, grep, mkdir, rmdir, rm.

Utworzono przykładowy katalog projektowy demo i napisano skrypt `lista_katalogow.sh` wypisujący ścieżki wszystkich katalogów projektu demo (dostępny w `blok1/skrypty`)

Na testowym pliku .tsv, opisującym zliczenia genów o różnych biotypach, pochodzących z kilku choromosomów:
- wypisano nazwy genów o biotypie `lncRNA` potokiem `grep lncRNA geny.tsv | cut -f1`
- określono liczebności genów pochodzących z każdego chromosomu potokiem `tail -n +2 geny.tsv | cut -f 2 | sort | uniq -c`
- wypisano gen o najmniejszej niezerowej liczbie zliczeń poprzez zastosowanie `awk -F'\t' 'NR == 1 || $4 >= 1' geny.tsv | tail -n +2 | sort -t$'\t' -k4,4nr | tail -n1` (awk w celu filtrowania kolumny liczeń, by były większe od 0, następnie pominięcie nagłówka pliku w `tail`, sortowanie po wartościach zliczeń i wyodrębnienie ostatniego genu w tym układzie)
- policzono sumę zliczeń protein coding, używając programu awk:  
`awk -F'\t' 'NR > 1 && $3=="protein_coding" { s += $4 } END { print "suma:", s }' geny.tsv` (tzn. suma czwartej kolumny tam gdzie biotyp to `protein_coding`)

### Tworzenie środowisk conda
Z pliku `qc-env.yml` utworzono środowisko conda z programami do kontroli jakości odczytów sekwencjonowania. Zweryfikowano wersje zainstalowanych w tym środowisku pakietów narzędzi bioinformatycznych.

Utworzono plik qc-from-history.yml (dostępny w `blok1/skrypty`), zawierający zainstalowane pakiety i kanały predefiniowanego wcześniej środowiska `qc`.

Porównano również wyeksportowany plik YAML z oryginalnym, i stwierdzono w nim brak obecnego w oryginale kanału `conda-forge`, poza tym zainstalowane pakiety były jednakowe. Plik porównano również z pełną listą pakietów środowiska (`mamba env export -n qc | wc -l`). Wskazuje on na obecność 149 zainstalowanych pakietów, podczas gdy pliki `qc-env.yml` i `qc-from-history.yml` pokazują tylko 3 programy (fastqc, multiqc, fastp).

Napisano plik YAML określający środowisko `seqkit` z programem seqkit w wersji 2 oraz przetestowano działanie programu seqkit na testowym pliku `mini.fq` używając komendy `seqkit stats`.

### Status dostępu do BEM2
Klaster obliczeniowy działa i możliwy jest do niego dostęp przez ssh.