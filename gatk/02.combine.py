#!/usr/bin/env python3
import os
import glob

BASE_DIR = "/vol/liubin/data"
REF = f"{BASE_DIR}/ref/genome.fa"
GVCF_DIR = f"{BASE_DIR}/03.gvcf"
OUT_DIR = f"{BASE_DIR}/04.combine_gvcf"
SCRIPT_DIR = f"{BASE_DIR}/scripts/combine_gvcf"
GATK_MEM = "100G"
CHROMS = [f"scaffold_{i}" for i in range(1, 10)]  # example: foxtail millet

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(SCRIPT_DIR, exist_ok=True)

gvcfs = sorted(glob.glob(f"{GVCF_DIR}/*.g.vcf.gz"))
if not gvcfs:
    raise FileNotFoundError(f"没有在 {GVCF_DIR} 中找到 *.g.vcf.gz")

print(f"Found {len(gvcfs)} gVCF files")

variants = " ".join(f"--variant {x}" for x in gvcfs)

for chrom in CHROMS:
    outfile = f"{OUT_DIR}/{chrom}.combined.g.vcf.gz"
    script = f"{SCRIPT_DIR}/{chrom}.combine_gvcf.sh"
    lines = [
        "#!/bin/bash",
        "set -euo pipefail",
        f"echo '[START] {chrom} '$(date)",
        f'gatk --java-options "-Xmx{GATK_MEM}" CombineGVCFs -R {REF} {variants} -L {chrom} -O {outfile}',
        f"echo '[DONE] {chrom} '$(date)"
    ]
    with open(script, "w") as f:
        f.write("\n".join(lines) + "\n")
    os.chmod(script, 0o755)
