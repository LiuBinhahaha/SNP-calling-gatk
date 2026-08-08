#!/bin/bash
chr=$(seq 1 9);
# parallel -j 9 'echo {} && gatk GenotypeGVCFs -R /home/liubin/ref/setaria_v2.2/Sitalica_312_v2.fa -V gendb:///vol/liubin/NX15/GenomicsDB_sh/database_scaffold_{} -O /vol/liubin/NX15/GenotypeGVCFs/chr{}.vcf' ::: "${chr[@]}"

# cd /vol/liubin/NX15/GenotypeGVCFs

# # select SNPs
# parallel -j 9 'echo {} && gatk SelectVariants -select-type SNP -V chr{}.vcf -O chr{}_snp.vcf' ::: "${chr[@]}"
# # select INDELs
# parallel -j 9 'echo {} && gatk SelectVariants -select-type INDEL -V chr{}.vcf -O chr{}_indel.vcf' ::: "${chr[@]}"

# Hard filter SNPs
# chr=$(seq 1 9);
# parallel -j 9 'echo {} && gatk VariantFiltration -V chr{}_snp.vcf \
#                                                  --filter-expression "QD < 2.0" --filter-name "LowQD" \
#                                                  --filter-expression "MQ < 40.0" --filter-name "MQ40.0" \
#                                                  --filter-expression "FS > 60.0" --filter-name "FS60.0" \
#                                                  --filter-expression "SOR > 3.0" --filter-name "SOR3.0" \
#                                                  --filter-expression "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
#                                                  --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8.0" \
#                                                  -O chr{}_snp_hard.vcf' ::: "${chr[@]}"

# Hard filter INDELs
# parallel -j 9 'echo {} && gatk VariantFiltration -V chr{}_indel.vcf \
#                                                  --filter-expression "QD < 2.0" --filter-name "LowQD" \
#                                                  --filter-expression "FS > 200.0" --filter-name "FS200" \
#                                                  --filter-expression "SOR > 10.0" --filter-name "SOR10" \
#                                                  --filter-expression "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
#                                                  --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8.0 \
#                                                  -O chr{}_indel_hard.vcf' ::: "${chr[@]}"

gatk MergeVcfs -I chr1_snp_hard.vcf -I chr2_snp_hard.vcf -I chr3_snp_hard.vcf -I chr4_snp_hard.vcf -I chr5_snp_hard.vcf -I chr6_snp_hard.vcf -I chr7_snp_hard.vcf -I chr8_snp_hard.vcf -I chr9_snp_hard.vcf -O raw_snp_hard.vcf
# gatk MergeVcfs -I chr1_indel_hard.vcf -I chr2_indel_hard.vcf -I chr3_indel_hard.vcf -I chr4_indel_hard.vcf -I chr5_indel_hard.vcf -I chr6_indel_hard.vcf -I chr7_indel_hard.vcf -I chr8_indel_hard.vcf -I chr9_indel_hard.vcf -O raw_indel_hard.vcf

# bgzip raw_snp_hard.vcf
# bcftools index raw_snp_hard.vcf.gz
# bgzip raw_indel_hard.vcf
# bcftools index raw_indel_hard.vcf.gz
