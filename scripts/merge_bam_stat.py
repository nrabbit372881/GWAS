
import os

infile = snakemake.input.stats
outfile = snakemake.output.tsv

with open(infile) as f:
    for line in f:
        if line.startswith("PAIR"):
            cols = line.strip().split("\t")
            total_reads = cols[1]
            aligned_reads = cols[5]
            pct_aligned = cols[6]

sample = os.path.basename(infile).split(".")[0]
sample = sample.split("_")[0] 


with open(outfile, 'w') as out:

    out.write("sample\ttotal_reads\taligned_reads\tpct_aligned\n")
    out.write(f"{sample}\t{total_reads}\t{aligned_reads}\t{pct_aligned}\n")