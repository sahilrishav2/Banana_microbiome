#!/usr/bin/env bash
set -euo pipefail

# --- Threads & Resources ---
THREADS_QC=20
THREADS_ALIGN=20
THREADS_HUMANN=40
FASTERQ_MEM="100GB"

# --- Reference & Databases ---
# BioProjects: PRJNA1127300, PRJNA837781, PRJNA630300, PRJNA494072
HOST_FASTA="ref/Musa_acuminata.fa.gz"
HOST_INDEX_PREFIX="ref/banana_index"
METAPHLAN_STAT_Q=0.15

# --- Directories ---
RAW_DIR="results/01_raw_sra"
TRIM_DIR="results/02_fastp"
HOST_RM_DIR="results/03_host_removed"
MPA_DIR="results/04_metaphlan"
HUMANN_DIR="results/05_humann"

mkdir -p "$RAW_DIR" "$TRIM_DIR" "$HOST_RM_DIR" "$MPA_DIR" "$HUMANN_DIR"
