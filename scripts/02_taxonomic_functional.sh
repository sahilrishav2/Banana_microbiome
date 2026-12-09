#!/usr/bin/env bash
set -euo pipefail
source config/pipeline_config.sh

# 1. Taxonomic profiling with MetaPhlAn4 (CHOCOPhlAn, bacteria-focused)
for r1 in "$HOST_RM_DIR"/*_host_removed.1.fastq.bz2; do
  [[ -e "$r1" ]] || continue
  sample=$(basename "$r1" _host_removed.1.fastq.bz2)
  r2="$HOST_RM_DIR/${sample}_host_removed.2.fastq.bz2"

  metaphlan "$r1,$r2" \
    --bowtie2out "$MPA_DIR/${sample}.bowtie2.bz2" \
    --nproc "$THREADS_ALIGN" \
    --input_type fastq \
    --stat_q "$METAPHLAN_STAT_Q" \
    --ignore_eukaryotes \
    --ignore_archaea \
    -o "$MPA_DIR/${sample}_metagenome.txt"
done

# 2. Functional profiling with HUMAnN3 using MetaPhlAn taxonomic profile
for fq in "$HOST_RM_DIR"/*_merge.fastq; do
  [[ -e "$fq" ]] || continue
  sample=$(basename "$fq" _merge.fastq)
  tax_profile="$MPA_DIR/${sample}_metagenome.txt"

  if [[ ! -f "$tax_profile" ]]; then
    echo "Warning: taxonomic profile '$tax_profile' not found; skipping $sample" >&2
    continue
  fi

  outdir="$HUMANN_DIR/${sample}"
  mkdir -p "$outdir"

  humann \
    --input "$fq" \
    --output "$outdir" \
    --threads "$THREADS_HUMANN" \
    --taxonomic-profile "$tax_profile" \
    --memory-use maximum
done

# 3. Collect and join HUMAnN3 gene family tables
mkdir -p "$HUMANN_DIR/gene_families"
find "$HUMANN_DIR" -maxdepth 2 -name "*_merge_genefamilies.tsv" -exec cp {} "$HUMANN_DIR/gene_families/" \;

humann_join_tables \
  --input "$HUMANN_DIR/gene_families" \
  --output "$HUMANN_DIR/banana_microbiome_genefamilies.tsv" \
  --file_name merge_genefamilies

# --- Utility helpers from rough notes ---
# Clean HUMAnN column headers in place:
# sed -i '1 s/_merge_Abundance-RPKs//g' "$HUMANN_DIR/banana_microbiome_genefamilies.tsv"
#
# Filter rows matching a specific species in R:
# agro_tume_rows <- g[grep("g__Agrobacterium\\.s__Agrobacterium_tumefaciens", rownames(g)), ]
# ba_rows        <- d[grep("g__Bradyrhizobium\\.s__Bradyrhizobium_arachidis", rownames(d)), ]
# ls_rows        <- d[grep("g__Lysobacter\\.s__Lysobacter_soli", rownames(d)), ]
