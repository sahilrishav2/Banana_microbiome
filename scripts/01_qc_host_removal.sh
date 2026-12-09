#!/usr/bin/env bash
set -euo pipefail
source config/pipeline_config.sh

ACC_LIST="${1:-data/sra_accession_list.txt}"

# 1. Download SRA runs and convert to paired-end FASTQ
prefetch --option-file "$ACC_LIST" --output-directory "$RAW_DIR"
for sra in "$RAW_DIR"/*/*.sra "$RAW_DIR"/*.sra; do
  [[ -e "$sra" ]] || continue
  fasterq-dump --split-files "$sra" -m "$FASTERQ_MEM" -e "$THREADS_HUMANN" -O "$RAW_DIR"
done

# 2. Raw read QC summary
fastqc -t "$THREADS_QC" "$RAW_DIR"/*.fastq* -o "$RAW_DIR"
multiqc "$RAW_DIR" -o "$RAW_DIR/multiqc_report"

# 3. Adapter detection and quality trimming (sliding window 4, mean Q >= 20, min length 50)
for r1 in "$RAW_DIR"/*_1.fastq.gz; do
  [[ -e "$r1" ]] || continue
  base=$(basename "$r1" _1.fastq.gz)
  r2="$RAW_DIR/${base}_2.fastq.gz"

  fastp \
    -i "$r1" \
    -I "$r2" \
    -o "$TRIM_DIR/${base}.out.1.fastq.gz" \
    -O "$TRIM_DIR/${base}.out.2.fastq.gz" \
    --detect_adapter_for_pe \
    --thread "$THREADS_QC" \
    --cut_front \
    --cut_front_window_size 4 \
    --cut_front_mean_quality 20 \
    --cut_tail \
    --cut_tail_window_size 4 \
    --cut_tail_mean_quality 20 \
    --length_required 50
done

# 4. Build Musa acuminata index if not already built
if [[ ! -f "${HOST_INDEX_PREFIX}.1.bt2" ]]; then
  bowtie2-build --threads "$THREADS_ALIGN" -f "$HOST_FASTA" "$HOST_INDEX_PREFIX"
fi

# 5. Remove host reads and retain unmapped (microbial) paired reads
for r1 in "$TRIM_DIR"/*.out.1.fastq.gz; do
  [[ -e "$r1" ]] || continue
  sample=$(basename "$r1" .out.1.fastq.gz)
  r2="$TRIM_DIR/${sample}.out.2.fastq.gz"

  bowtie2 \
    -p "$THREADS_ALIGN" \
    -x "$HOST_INDEX_PREFIX" \
    -1 "$r1" \
    -2 "$r2" \
    --un-conc-bz2 "$HOST_RM_DIR/${sample}_host_removed" \
    | samtools view -@ 4 -bS - > "$HOST_RM_DIR/${sample}_mapped_and_unmapped.bam"
done
