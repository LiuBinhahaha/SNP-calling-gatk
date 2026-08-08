import pandas as pd
import subprocess

df = pd.read_csv('/mnt/x20828/liubin/liubin/sample_680.txt', header=None).iloc[:, 0].to_list()

for s in df:
    out = open(f'/mnt/x20828/liubin/liubin/{s}.sh', 'w')
    out.write("#!/bin/bash\n")
    out.write("cd /mnt/x20828/HQlab_public/HJM_NX15_RNA-seq\n")
    out.write("export SENTIEON_LICENSE=xxxxxx\n")
    out.write("sentieon=/home/zhaosm/sentieon/sentieon-genomics-202308.03/bin/sentieon\n")
    out.write("ref_fa=/home/liubin/ref/setaria_v2.2/Sitalica_312_v2.fa\n")
    out.write("bwa_idx=/home/liubin/ref/setaria_v2.2/Sitalica_312_v2.fa\n")
    out.write(f"fastp -w 10 -i /mnt/x20828/liubin/liubin/{s}_1.fastq.gz -o {s}_1_filtered.fq.gz -I /mnt/x20828/liubin/liubin/{s}_2.fastq.gz -O {s}_2_filtered.fq.gz\n")
    out.write(f"${{sentieon}} bwa mem -t 8 -R '@RG\\tID:{s}\\tSM:{s}\\tPL:ILLUMINA' ${{bwa_idx}} {s}_1_filtered.fq.gz {s}_2_filtered.fq.gz | samtools view -b -h -O BAM -o {s}.bam -\n")

    out.write(f"sambamba sort --tmpdir=./ -t 8 -o {s}.sorted.bam {s}.bam\n")

    out.write(f"${{sentieon}} driver -t 8 -r ${{ref_fa}} -i {s}.sorted.bam --algo LocusCollector --fun score_info {s}.score.txt.gz\n")

    out.write(f"${{sentieon}} driver -t 8 -r ${{ref_fa}} -i {s}.sorted.bam --algo Dedup --rmdup --score_info {s}.score.txt.gz {s}.dedup.bam\n")

    out.write(f"samtools index -b {s}.dedup.bam\n")

    out.write(f"${{sentieon}} driver -t 8 -r ${{ref_fa}} -i {s}.dedup.bam --algo Haplotyper --emit_mode gvcf --emit_conf=30 --call_conf=30 {s}.gvcf.gz\n")

    out.write(f"bcftools index -c {s}.gvcf.gz\n")
    out.write(f"rm {s}_1_filtered.fq.gz {s}_2_filtered.fq.gz {s}.bam {s}.sorted.bam\n")
    out.close()
    subprocess.run([f'chmod +x /mnt/x20828/liubin/liubin/{s}.sh'], shell=True)

# sample=$(ls *.sh); for i in ${sample}; do qsub -l cpu=10:mem=40G --env -cwd ${i}; done
