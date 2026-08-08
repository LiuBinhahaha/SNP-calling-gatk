# SNP and Indel Calling by Sentieon or GATK

Pipeline for SNP and Indel calling from paired-end whole-genome resequencing data using **GATK4** or **Sentieon**.

The pipeline is designed for foxtail millet (*Setaria italica*) and processes the nine chromosomes (`scaffold_1` to `scaffold_9`) independently during joint genotyping.

## Workflow

```text
Raw FASTQ
    │
    ▼
fastp
    │
    ▼
Clean FASTQ
    │
    ▼
BWA mapping
    │
    ▼
Sort BAM
    │
    ▼
MAPQ filtering
    │
    ▼
Mark / remove duplicates
    │
    ▼
HaplotypeCaller / Haplotyper
    │
    ▼
Sample-level gVCF
    │
    ├─────────────────────────────────┐
    │                                 │
    ▼                                 ▼
GATK                           Sentieon
GenomicsDBImport               GVCFtyper
    │                                 │
    ▼                                 │
GenotypeGVCFs                  │
    │                                 │
    └──────────────┬──────────────────┘
                   ▼
           Joint-called VCF
                   │
                   ▼
            Select SNP / Indel
                   │
                   ▼
           Variant filtration
                   │
                   ▼
        Merge SNPs and Indels
                   │
                   ▼
          Merge chromosomes
                   │
                   ▼
              Final VCF
```

## 1. Software requirements

Required:

- Python >= 3
- fastp
- BWA
- SAMtools
- BCFtools
- GNU Parallel

For the GATK workflow:

- GATK4

For the Sentieon workflow:

- Sentieon Genomics
- Valid Sentieon license

Check that the programs are available:

```bash
which fastp
which bwa
which samtools
which bcftools
which parallel
which gatk
which sentieon
```

## 2. Project directory

All analysis paths are under:

```text
/vol/liubin/data
```

Recommended directory structure:

```text
/vol/liubin/data/
├── raw/
├── ref/
│   └── Sitalica_312_v2.fa
├── 01.clean/
├── 02.bam/
├── 03.gvcf/
├── 04.genomicsdb/
├── 05.genotype_gvcfs/
├── 06.filter/
├── 07.final/
├── tmp/
├── logs/
├── scripts/
└── samples.tsv
```

Create directories:

```bash
mkdir -p /vol/liubin/data/{raw,ref,01.clean,02.bam,03.gvcf,04.genomicsdb,05.genotype_gvcfs,06.filter,07.final,tmp,logs,scripts}
```

## 3. Input sample information

Prepare:

```text
/vol/liubin/data/samples.tsv
```

The file contains three tab-separated columns:

```text
sample	R1	R2
A1	/vol/liubin/data/raw/A1_R1.fastq.gz	/vol/liubin/data/raw/A1_R2.fastq.gz
A2	/vol/liubin/data/raw/A2_R1.fastq.gz	/vol/liubin/data/raw/A2_R2.fastq.gz
A3	/vol/liubin/data/raw/A3_R1.fastq.gz	/vol/liubin/data/raw/A3_R2.fastq.gz
```

The `sample` column must contain a unique sample ID.

## 4. Reference genome

Reference genome:

```text
/vol/liubin/data/ref/Sitalica_312_v2.fa
```

Set the main variables:

```bash
BASE=/vol/liubin/data
REF=${BASE}/ref/Sitalica_312_v2.fa
```

### 4.1 Build BWA index

Run only once:

```bash
bwa index ${REF}
```

### 4.2 Build FASTA index

```bash
samtools faidx ${REF}
```

### 4.3 Build GATK sequence dictionary

```bash
gatk CreateSequenceDictionary \
-R ${REF} \
-O ${BASE}/ref/Sitalica_312_v2.dict
```

The reference directory should then contain files such as:

```text
Sitalica_312_v2.fa
Sitalica_312_v2.fa.fai
Sitalica_312_v2.dict
Sitalica_312_v2.fa.amb
Sitalica_312_v2.fa.ann
Sitalica_312_v2.fa.bwt
Sitalica_312_v2.fa.pac
Sitalica_312_v2.fa.sa
```

---

# Part I. GATK workflow

## 5. Sample-level variant calling

Each sample is processed independently:

```text
FASTQ
 ↓
fastp
 ↓
BWA
 ↓
Sort
 ↓
MAPQ >= 20
 ↓
MarkDuplicates
 ↓
HaplotypeCaller
 ↓
sample.g.vcf.gz
```

### 5.1 fastp

Example:

```bash
fastp \
-w 16 \
-i /vol/liubin/data/raw/A1_R1.fastq.gz \
-I /vol/liubin/data/raw/A1_R2.fastq.gz \
-o /vol/liubin/data/01.clean/A1_R1.clean.fastq.gz \
-O /vol/liubin/data/01.clean/A1_R2.clean.fastq.gz \
-j /vol/liubin/data/01.clean/A1.fastp.json \
-h /vol/liubin/data/01.clean/A1.fastp.html
```

### 5.2 BWA mapping

```bash
bwa mem \
-M \
-t 16 \
-R "@RG\tID:A1\tSM:A1\tPL:Illumina" \
/vol/liubin/data/ref/Sitalica_312_v2.fa \
/vol/liubin/data/01.clean/A1_R1.clean.fastq.gz \
/vol/liubin/data/01.clean/A1_R2.clean.fastq.gz \
| samtools view -@ 16 -Sb -o /vol/liubin/data/02.bam/A1.bam -
```

The sample ID in `SM` must correspond to the sample name.

### 5.3 Sort BAM

```bash
samtools sort \
-@ 16 \
-m 2G \
-O bam \
-o /vol/liubin/data/02.bam/A1.sorted.bam \
/vol/liubin/data/02.bam/A1.bam
```

### 5.4 MAPQ filtering

For the current workflow:

```bash
samtools view \
-@ 16 \
-q 20 \
-F 3332 \
-b \
-o /vol/liubin/data/02.bam/A1.sorted.q20.bam \
/vol/liubin/data/02.bam/A1.sorted.bam
```

### 5.5 MarkDuplicates

```bash
gatk --java-options "-Xmx40G" MarkDuplicates \
-I /vol/liubin/data/02.bam/A1.sorted.q20.bam \
-O /vol/liubin/data/02.bam/A1.sorted.q20.markdup.bam \
-M /vol/liubin/data/02.bam/A1.markdup.metrics.txt
```

### 5.6 BAM index

```bash
samtools index \
-@ 16 \
/vol/liubin/data/02.bam/A1.sorted.q20.markdup.bam
```

### 5.7 HaplotypeCaller

Generate one gVCF for each sample:

```bash
gatk --java-options "-Xmx40G" HaplotypeCaller \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
--emit-ref-confidence GVCF \
-I /vol/liubin/data/02.bam/A1.sorted.q20.markdup.bam \
-O /vol/liubin/data/03.gvcf/A1.g.vcf.gz
```

Expected output:

```text
/vol/liubin/data/03.gvcf/
├── A1.g.vcf.gz
├── A1.g.vcf.gz.tbi
├── A2.g.vcf.gz
├── A2.g.vcf.gz.tbi
├── A3.g.vcf.gz
├── A3.g.vcf.gz.tbi
└── ...
```

Intermediate BAM files can be removed after the final BAM and gVCF have been checked:

```bash
rm -f A1.bam A1.sorted.bam A1.sorted.q20.bam
```

Do not remove:

```text
A1.sorted.q20.markdup.bam
A1.sorted.q20.markdup.bam.bai
A1.g.vcf.gz
A1.g.vcf.gz.tbi
```

---

## 6. Joint genotyping

Two alternative methods can be used:

```text
Method A:
gVCFs
 ↓
GenomicsDBImport
 ↓
GenotypeGVCFs

Method B:
gVCFs
 ↓
CombineGVCFs
 ↓
GenotypeGVCFs
```

**Do not run both methods for the same analysis.**

For a large population, the GenomicsDB workflow is used below.

---

# Method A: GenomicsDBImport

## 7. Create a gVCF sample map

Create:

```text
/vol/liubin/data/gvcf.sample_map.tsv
```

Example:

```text
A1	/vol/liubin/data/03.gvcf/A1.g.vcf.gz
A2	/vol/liubin/data/03.gvcf/A2.g.vcf.gz
A3	/vol/liubin/data/03.gvcf/A3.g.vcf.gz
```

It can be generated automatically:

```bash
GVCF_DIR=/vol/liubin/data/03.gvcf
MAP=/vol/liubin/data/gvcf.sample_map.tsv
> ${MAP}
for f in ${GVCF_DIR}/*.g.vcf.gz; do
sample=$(basename ${f} .g.vcf.gz)
printf "%s\t%s\n" "${sample}" "${f}" >> ${MAP}
done
```

Check:

```bash
head /vol/liubin/data/gvcf.sample_map.tsv
wc -l /vol/liubin/data/gvcf.sample_map.tsv
```

The number of lines should equal the number of samples.

## 8. GenomicsDBImport by chromosome

The nine chromosomes are processed independently:

```text
scaffold_1
scaffold_2
scaffold_3
scaffold_4
scaffold_5
scaffold_6
scaffold_7
scaffold_8
scaffold_9
```

Example for chromosome 1:

```bash
gatk --java-options "-Xmx40G" GenomicsDBImport \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
--sample-name-map /vol/liubin/data/gvcf.sample_map.tsv \
--genomicsdb-workspace-path /vol/liubin/data/04.genomicsdb/database_scaffold_1 \
--batch-size 50 \
--reader-threads 4 \
--tmp-dir /vol/liubin/data/tmp \
-L scaffold_1
```

Run all nine chromosomes with GNU Parallel:

```bash
#!/bin/bash
set -euo pipefail
REF=/vol/liubin/data/ref/Sitalica_312_v2.fa
MAP=/vol/liubin/data/gvcf.sample_map.tsv
DB=/vol/liubin/data/04.genomicsdb
TMP=/vol/liubin/data/tmp
export REF MAP DB TMP
parallel -j 9 'echo "Running scaffold_{}" && gatk --java-options "-Xmx40G" GenomicsDBImport -R "$REF" --sample-name-map "$MAP" --genomicsdb-workspace-path "$DB/database_scaffold_{}" --batch-size 50 --reader-threads 4 --tmp-dir "$TMP" -L scaffold_{}' ::: {1..9}
```

Expected output:

```text
/vol/liubin/data/04.genomicsdb/
├── database_scaffold_1/
├── database_scaffold_2/
├── database_scaffold_3/
├── database_scaffold_4/
├── database_scaffold_5/
├── database_scaffold_6/
├── database_scaffold_7/
├── database_scaffold_8/
└── database_scaffold_9/
```

A GenomicsDB workspace should be created in a new or empty directory.

If a failed GenomicsDBImport needs to be restarted, remove the incomplete chromosome database before rerunning that chromosome.

---

## 9. GenotypeGVCFs

Genotype each chromosome independently.

Example:

```bash
gatk GenotypeGVCFs \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
-V gendb:///vol/liubin/data/04.genomicsdb/database_scaffold_1 \
-L scaffold_1 \
-O /vol/liubin/data/05.genotype_gvcfs/scaffold_1.raw.vcf.gz
```

Run chromosomes 1–9 in parallel:

```bash
#!/bin/bash
set -euo pipefail
REF=/vol/liubin/data/ref/Sitalica_312_v2.fa
DB=/vol/liubin/data/04.genomicsdb
OUT=/vol/liubin/data/05.genotype_gvcfs
mkdir -p ${OUT}
export REF DB OUT
parallel -j 9 'echo "Running scaffold_{}" && gatk GenotypeGVCFs -R "$REF" -V gendb://"$DB/database_scaffold_{}" -L scaffold_{} -O "$OUT/scaffold_{}.raw.vcf.gz"' ::: {1..9}
```

Expected output:

```text
scaffold_1.raw.vcf.gz
scaffold_2.raw.vcf.gz
scaffold_3.raw.vcf.gz
scaffold_4.raw.vcf.gz
scaffold_5.raw.vcf.gz
scaffold_6.raw.vcf.gz
scaffold_7.raw.vcf.gz
scaffold_8.raw.vcf.gz
scaffold_9.raw.vcf.gz
```

The number of simultaneous jobs (`-j`) should be adjusted according to the available CPU and memory on the compute node.

---

# Method B: CombineGVCFs

This method is an alternative to GenomicsDBImport.

Do not perform this section when Method A has already been used.

Example for chromosome 1:

```bash
gatk --java-options "-Xmx100G" CombineGVCFs \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
--variant /vol/liubin/data/03.gvcf/A1.g.vcf.gz \
--variant /vol/liubin/data/03.gvcf/A2.g.vcf.gz \
--variant /vol/liubin/data/03.gvcf/A3.g.vcf.gz \
-L scaffold_1 \
-O /vol/liubin/data/04.combine_gvcf/scaffold_1.combined.g.vcf.gz
```

Then:

```bash
gatk GenotypeGVCFs \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
-V /vol/liubin/data/04.combine_gvcf/scaffold_1.combined.g.vcf.gz \
-L scaffold_1 \
-O /vol/liubin/data/05.genotype_gvcfs/scaffold_1.raw.vcf.gz
```

Repeat independently for `scaffold_1` to `scaffold_9`.

---

# Part II. Sentieon workflow

## 10. Sentieon sample-level calling

Sentieon can be used instead of GATK for sample-level germline variant calling.

The general workflow is:

```text
FASTQ
 ↓
fastp
 ↓
sentieon bwa mem
 ↓
sort
 ↓
MAPQ filtering
 ↓
LocusCollector
 ↓
Dedup
 ↓
Haplotyper --emit_mode gvcf
 ↓
sample.g.vcf.gz
```

Set the main variables:

```bash
BASE=/vol/liubin/data
REF=${BASE}/ref/Sitalica_312_v2.fa
THREADS=16
```

### 10.1 Mapping and sorting

```bash
sentieon bwa mem \
-M \
-R "@RG\tID:A1\tSM:A1\tPL:Illumina" \
-t ${THREADS} \
${REF} \
${BASE}/01.clean/A1_R1.clean.fastq.gz \
${BASE}/01.clean/A1_R2.clean.fastq.gz \
| sentieon util sort \
-o ${BASE}/02.bam/A1.sorted.bam \
-t ${THREADS} \
--sam2bam \
-i -
```

### 10.2 MAPQ filtering

```bash
samtools view \
-@ ${THREADS} \
-q 20 \
-F 3332 \
-b \
-o ${BASE}/02.bam/A1.sorted.q20.bam \
${BASE}/02.bam/A1.sorted.bam
```

### 10.3 LocusCollector

```bash
sentieon driver \
-t ${THREADS} \
-i ${BASE}/02.bam/A1.sorted.q20.bam \
--algo LocusCollector \
--fun score_info \
${BASE}/02.bam/A1.score.txt
```

### 10.4 Dedup

```bash
sentieon driver \
-t ${THREADS} \
-i ${BASE}/02.bam/A1.sorted.q20.bam \
--algo Dedup \
--rmdup \
--score_info ${BASE}/02.bam/A1.score.txt \
--metrics ${BASE}/02.bam/A1.dedup.metrics.txt \
${BASE}/02.bam/A1.dedup.bam
```

Index BAM:

```bash
samtools index \
-@ ${THREADS} \
${BASE}/02.bam/A1.dedup.bam
```

### 10.5 Haplotyper

Generate a sample-level gVCF:

```bash
sentieon driver \
-r ${REF} \
-t ${THREADS} \
-i ${BASE}/02.bam/A1.dedup.bam \
--algo Haplotyper \
--emit_mode gvcf \
${BASE}/03.gvcf/A1.g.vcf.gz
```

Repeat for all samples.

## 11. Sentieon joint genotyping

Sentieon `GVCFtyper` performs joint genotyping from sample-level gVCFs.

Example for chromosome 1:

```bash
sentieon driver \
-r /vol/liubin/data/ref/Sitalica_312_v2.fa \
-t 16 \
--interval scaffold_1 \
--algo GVCFtyper \
-v /vol/liubin/data/03.gvcf/A1.g.vcf.gz \
-v /vol/liubin/data/03.gvcf/A2.g.vcf.gz \
-v /vol/liubin/data/03.gvcf/A3.g.vcf.gz \
/vol/liubin/data/05.genotype_gvcfs/scaffold_1.raw.vcf.gz
```

Repeat for chromosomes 1–9:

```text
scaffold_1.raw.vcf.gz
...
scaffold_9.raw.vcf.gz
```

The Sentieon and GATK workflows converge at the chromosome-level joint VCF stage.

---

# Part III. Variant filtration

## 12. Extract SNPs

Example for chromosome 1:

```bash
gatk SelectVariants \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
--select-type-to-include SNP \
-V /vol/liubin/data/05.genotype_gvcfs/scaffold_1.raw.vcf.gz \
-O /vol/liubin/data/06.filter/scaffold_1.snp.raw.vcf.gz
```

## 13. SNP hard filtering

The following filters are used:

```text
QD < 2.0
MQ < 40.0
FS > 60.0
SOR > 3.0
MQRankSum < -12.5
ReadPosRankSum < -8.0
```

Command:

```bash
gatk VariantFiltration \
-V /vol/liubin/data/06.filter/scaffold_1.snp.raw.vcf.gz \
--filter-expression "QD < 2.0" \
--filter-name "LowQD" \
--filter-expression "MQ < 40.0" \
--filter-name "MQ40" \
--filter-expression "FS > 60.0" \
--filter-name "FS60" \
--filter-expression "SOR > 3.0" \
--filter-name "SOR3" \
--filter-expression "MQRankSum < -12.5" \
--filter-name "MQRankSum-12.5" \
--filter-expression "ReadPosRankSum < -8.0" \
--filter-name "ReadPosRankSum-8" \
-O /vol/liubin/data/06.filter/scaffold_1.snp.filtered.vcf.gz
```

`VariantFiltration` annotates variants in the `FILTER` field.

To retain only PASS SNPs:

```bash
bcftools view \
-f PASS \
-Oz \
-o /vol/liubin/data/06.filter/scaffold_1.snp.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_1.snp.filtered.vcf.gz

bcftools index -t \
/vol/liubin/data/06.filter/scaffold_1.snp.PASS.vcf.gz
```

---

## 14. Extract Indels

```bash
gatk SelectVariants \
-R /vol/liubin/data/ref/Sitalica_312_v2.fa \
--select-type-to-include INDEL \
-V /vol/liubin/data/05.genotype_gvcfs/scaffold_1.raw.vcf.gz \
-O /vol/liubin/data/06.filter/scaffold_1.indel.raw.vcf.gz
```

## 15. Indel hard filtering

The following filters are used:

```text
QD < 2.0
FS > 200.0
SOR > 10.0
MQRankSum < -12.5
ReadPosRankSum < -8.0
```

Command:

```bash
gatk VariantFiltration \
-V /vol/liubin/data/06.filter/scaffold_1.indel.raw.vcf.gz \
--filter-expression "QD < 2.0" \
--filter-name "LowQD" \
--filter-expression "FS > 200.0" \
--filter-name "FS200" \
--filter-expression "SOR > 10.0" \
--filter-name "SOR10" \
--filter-expression "MQRankSum < -12.5" \
--filter-name "MQRankSum-12.5" \
--filter-expression "ReadPosRankSum < -8.0" \
--filter-name "ReadPosRankSum-8" \
-O /vol/liubin/data/06.filter/scaffold_1.indel.filtered.vcf.gz
```

Retain only PASS Indels:

```bash
bcftools view \
-f PASS \
-Oz \
-o /vol/liubin/data/06.filter/scaffold_1.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_1.indel.filtered.vcf.gz

bcftools index -t \
/vol/liubin/data/06.filter/scaffold_1.indel.PASS.vcf.gz
```

Repeat SNP and Indel filtering for all chromosomes.

---

## 16. Merge SNPs and Indels for each chromosome

Example for chromosome 1:

```bash
gatk MergeVcfs \
-I /vol/liubin/data/06.filter/scaffold_1.snp.PASS.vcf.gz \
-I /vol/liubin/data/06.filter/scaffold_1.indel.PASS.vcf.gz \
-O /vol/liubin/data/06.filter/scaffold_1.snp.indel.PASS.vcf.gz
```

Repeat for:

```text
scaffold_1
scaffold_2
scaffold_3
scaffold_4
scaffold_5
scaffold_6
scaffold_7
scaffold_8
scaffold_9
```

Expected files:

```text
scaffold_1.snp.indel.PASS.vcf.gz
scaffold_2.snp.indel.PASS.vcf.gz
...
scaffold_9.snp.indel.PASS.vcf.gz
```

---

## 17. Merge chromosomes

Merge chromosome-level VCF files in chromosome order:

```bash
bcftools concat \
-Oz \
-o /vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_1.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_2.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_3.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_4.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_5.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_6.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_7.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_8.snp.indel.PASS.vcf.gz \
/vol/liubin/data/06.filter/scaffold_9.snp.indel.PASS.vcf.gz
```

Index:

```bash
bcftools index \
-t \
/vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz
```

Final output:

```text
/vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz
/vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz.tbi
```

---

# Part IV. Basic QC

## 18. Check sample number

```bash
bcftools query \
-l /vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz \
| wc -l
```

## 19. Count total variants

```bash
bcftools view \
-H /vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz \
| wc -l
```

## 20. Count SNPs

```bash
bcftools view \
-v snps \
-H /vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz \
| wc -l
```

## 21. Count Indels

```bash
bcftools view \
-v indels \
-H /vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz \
| wc -l
```

---

# Final directory structure

After completion:

```text
/vol/liubin/data/
├── raw/
│   └── *.fastq.gz
├── ref/
│   ├── Sitalica_312_v2.fa
│   ├── Sitalica_312_v2.fa.fai
│   └── Sitalica_312_v2.dict
├── 01.clean/
│   ├── *.clean.fastq.gz
│   ├── *.fastp.html
│   └── *.fastp.json
├── 02.bam/
│   ├── *.markdup.bam
│   ├── *.markdup.bam.bai
│   └── *.metrics.txt
├── 03.gvcf/
│   ├── *.g.vcf.gz
│   └── *.g.vcf.gz.tbi
├── 04.genomicsdb/
│   ├── database_scaffold_1/
│   ├── database_scaffold_2/
│   ├── ...
│   └── database_scaffold_9/
├── 05.genotype_gvcfs/
│   ├── scaffold_1.raw.vcf.gz
│   ├── ...
│   └── scaffold_9.raw.vcf.gz
├── 06.filter/
│   ├── scaffold_1.snp.PASS.vcf.gz
│   ├── scaffold_1.indel.PASS.vcf.gz
│   ├── scaffold_1.snp.indel.PASS.vcf.gz
│   ├── ...
│   └── scaffold_9.snp.indel.PASS.vcf.gz
├── 07.final/
│   ├── all.snp.indel.PASS.vcf.gz
│   ├── all.snp.indel.PASS.vcf.gz.tbi
│   └── all.snp.indel.PASS.stats.txt
├── tmp/
├── logs/
├── scripts/
├── samples.tsv
└── gvcf.sample_map.tsv
```

# Notes

1. Reference genome indexes only need to be generated once.
2. Each sample is processed independently until the gVCF stage.
3. Sample IDs in read groups should be unique and consistent with sample names.
4. Joint genotyping is performed independently for `scaffold_1` to `scaffold_9`.
5. For GATK, use either `GenomicsDBImport` or `CombineGVCFs`; do not use both for the same joint-calling workflow.
6. The GenomicsDB workflow is suitable for large sample populations.
7. `VariantFiltration` assigns filter labels; use a subsequent PASS-selection step when a PASS-only VCF is required.
8. SNPs and Indels are filtered separately.
9. Chromosome-level VCFs are merged only after chromosome-level processing is completed.
10. Intermediate files should only be deleted after downstream outputs have been checked.
11. The number of parallel jobs must be adjusted according to available CPU and memory.
12. This workflow does not include BQSR because the current Setaria SNP-calling workflow is based on the supplied pipeline without a BQSR step.

# Output

The primary final output is:

```text
/vol/liubin/data/07.final/all.snp.indel.PASS.vcf.gz
```

This VCF contains the genome-wide PASS SNP and Indel variants after chromosome-wise joint genotyping and hard filtering.