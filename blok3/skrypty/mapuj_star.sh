#!/bin/bash
# Mapowanie przyciętych odczytów UHR/HBR (blok 3).
# Wymaga aktywnego środowiska conda star_align oraz wyników bloku 2.
# Użycie: bash mapuj_star.sh
set -euo pipefail

TRIM=~/analiza2026/wyniki/blok2/fastp
REFS=~/analiza2026/dane/uhr_hbr/refs
WYNIKI=~/analiza2026/wyniki/blok3
WATKI=4

mkdir -p "$WYNIKI"/{refs,star_index,bam_star,logs_star}


# 1. Referencja: chr22 + ERCC
if [[ ! -f $WYNIKI/refs/genome.fa ]]; then
    cat "$REFS/22.fa" "$REFS/ERCC92.fa" > "$WYNIKI/refs/genome.fa"
    cat "$REFS/22.gtf" "$REFS/ERCC92.gtf" > "$WYNIKI/refs/genes.gtf"
fi


# 2. Indeks STAR (budowany raz)
if [[ ! -f "$WYNIKI/star_index/Genome" ]]; then
    STAR \
    --runThreadN $WATKI \
    --runMode genomeGenerate \
    --genomeDir "$WYNIKI/star_index" \
    --genomeFastaFiles "$WYNIKI/refs/genome.fa" \
    --sjdbGTFfile "$WYNIKI/refs/genes.gtf" \
    --sjdbOverhang 99 \
    --genomeSAindexNbases 11
fi


# 3. Mapowanie każdej próbki
for r1 in "$TRIM"/*_R1.trim.fq.gz; do
    s=$(basename "$r1" _R1.trim.fq.gz)
    echo ">>> STAR: $s"
    STAR \
    --runThreadN $WATKI \
    --genomeDir "$WYNIKI/star_index" \
    --readFilesIn "$TRIM/${s}_R1.trim.fq.gz" "$TRIM/${s}_R2.trim.fq.gz" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$WYNIKI/bam_star/${s}_" \
    --outSAMtype BAM SortedByCoordinate \
    --outTmpDir "/tmp/STARtmp_${s}"
    samtools index "$WYNIKI/bam_star/${s}_Aligned.sortedByCoord.out.bam"
    samtools flagstat "$WYNIKI/bam_star/${s}_Aligned.sortedByCoord.out.bam" \
        > "$WYNIKI/logs_star/${s}.flagstat.txt"
    samtools stats "$WYNIKI/bam_star/${s}_Aligned.sortedByCoord.out.bam" \
        > "$WYNIKI/logs_star/${s}.stats.txt"
done

echo "Gotowe. BAM: $WYNIKI/bam_star"