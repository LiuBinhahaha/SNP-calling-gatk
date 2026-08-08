#!/usr/bin/env python3
import os
import pandas as pd

BASE_DIR = "/vol/liubin/data"
SAMPLE_FILE = f"{BASE_DIR}/samples.tsv"
REF = f"{BASE_DIR}/ref/genome.fa"
SCRIPT_DIR = f"{BASE_DIR}/scripts/snp_calling"
CLEAN_DIR = f"{BASE_DIR}/01.clean"
BAM_DIR = f"{BASE_DIR}/02.bam"
GVCF_DIR = f"{BASE_DIR}/03.gvcf"
LOG_DIR = f"{BASE_DIR}/logs"

THREADS = 16
SORT_MEM = "2G"
GATK_MEM = "40G"

os.makedirs(SCRIPT_DIR, exist_ok=True)
os.makedirs(CLEAN_DIR, exist_ok=True)
os.makedirs(BAM_DIR, exist_ok=True)
os.makedirs(GVCF_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

samples = pd.read_csv(SAMPLE_FILE, sep="\t", dtype=str)

required_cols = {"sample", "R1", "R2"}
if not required_cols.issubset(samples.columns):
    raise ValueError("samples.tsv 必须包含三列：sample、R1、R2")

for _, row in samples.iterrows():
    sample = row["sample"]
    r1 = row["R1"]
    r2 = row["R2"]

    clean_r1 = f"{CLEAN_DIR}/{sample}_R1.clean.fastq.gz"
    clean_r2 = f"{CLEAN_DIR}/{sample}_R2.clean.fastq.gz"
    fastp_json = f"{CLEAN_DIR}/{sample}.fastp.json"
    fastp_html = f"{CLEAN_DIR}/{sample}.fastp.html"
    bam = f"{BAM_DIR}/{sample}.bam"
    sorted_bam = f"{BAM_DIR}/{sample}.sorted.bam"
    q20_bam = f"{BAM_DIR}/{sample}.sorted.q20.bam"
    markdup_bam = f"{BAM_DIR}/{sample}.sorted.q20.markdup.bam"
    metrics = f"{BAM_DIR}/{sample}.markdup.metrics.txt"
    gvcf = f"{GVCF_DIR}/{sample}.g.vcf.gz"
    script = f"{SCRIPT_DIR}/{sample}.snp_calling.sh"

    lines = [
        "#!/bin/bash",
        "set -euo pipefail",
        f"echo '[START] {sample} '$(date)",
        f"fastp -w {THREADS} -i {r1} -I {r2} -o {clean_r1} -O {clean_r2} -j {fastp_json} -h {fastp_html}",
        f'bwa mem -M -t {THREADS} -R "@RG\\tID:{sample}\\tSM:{sample}\\tPL:Illumina" {REF} {clean_r1} {clean_r2} | samtools view -@ {THREADS} -Sb -o {bam} -',
        f"samtools sort -@ {THREADS} -m {SORT_MEM} -O bam -o {sorted_bam} {bam}",
        f"samtools view -@ {THREADS} -q 20 -F 3332 -b -o {q20_bam} {sorted_bam}",
        f'gatk --java-options "-Xmx{GATK_MEM}" MarkDuplicates -I {q20_bam} -O {markdup_bam} -M {metrics}',
        f"samtools index -@ {THREADS} {markdup_bam}",
        f'gatk --java-options "-Xmx{GATK_MEM}" HaplotypeCaller -R {REF} --emit-ref-confidence GVCF -I {markdup_bam} -O {gvcf}',
        f"rm -f {bam} {sorted_bam} {q20_bam}",
        f"echo '[DONE] {sample} '$(date)"
    ]

    with open(script, "w") as f:
        f.write("\n".join(lines) + "\n")
    os.chmod(script, 0o755)
