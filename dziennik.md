# Dziennik przebiegu pracy - Analiza transkryptomu

## Blok 1.

### Vagrant + Virtualbox
W celu obsługi jednorodnie skonfigurowanego systemu w grupie zainstalowano program vagrant, który jest wrapperem dla aplikacji VirtualBox. Następnie ze wspólnego repozytorium pobrano obraz dla Ubuntu 24, następnie zainstalowano i skonfigurowano przez Vagrant.

### Narzędzia powłoki bash
W przygotowanym środowisku przystąpiono do testowania głównych poleceń systemowych związanych z tworzeniem, procesowaniem i edycją plików, jak head, tail, awk, grep, mkdir, rmdir, rm.
[...]

### Tworzenie środowisk conda
Utworzono plik YAML, zawierający zainstalowane pakiety i kanały predefiniowanego wcześniej środowiska `qc`. Ponadto, zweryfikowano wersje kilku obecnych w tym środowisku programów bioinformatyczych.

Porównano również wyeksportowany plik YAML z oryginalnym, i stwierdzono w nim brak obecnego w oryginale kanału `conda-forge`, poza tym zainstalowane pakiety były jednakowe. Plik porównano również z pełną listą pakietów środowiska (`mamba env export -n qc | wc -l`). Wskazuje on na obecność 149 zainstalowanych pakietów, podczas gdy pliki `qc-env.yml` i `qc-from-history.yml` pokazują tylko 3 programy (fastqc, multiqc, fastp).