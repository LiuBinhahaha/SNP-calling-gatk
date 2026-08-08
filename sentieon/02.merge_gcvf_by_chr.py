import pandas as pd
df = pd.read_csv('/mnt/x20828/test/gvcf.list', header=None)
sample = df[0].to_list()
gvcf_files = " ".join(sample)

for i in range(1, 10):
    chr = f"scaffold_{i}"
    out = open(f'04.merge_gcvf_chr{i}.sh', 'w')
    out.write("#!/bin/bash\n")
    out.write("cd /mnt/x20828/test\n")
    out.write("export SENTIEON_LICENSE=xxxxxx\n")
    out.write("sentieon=/home/zhaosm/sentieon/sentieon-genomics-202308.03/bin/sentieon\n")
    out.write("ref_fa=/home/liubin/ref/setaria_v2.2/Sitalica_312_v2.fa\n")

    out.write(f"${{sentieon}} driver -t 50 -r $ref_fa --interval {chr} --algo GVCFtyper {chr}.vcf.gz {gvcf_files}\n")
    out.write(f"bcftools index {chr}.vcf.gz\n")
    out.close()
