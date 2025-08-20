
import pandas as pd
import gzip

# Column names for GFF3
columnas = [
    "seqid", "source", "type", "start", "end",
    "score", "strand", "phase", "attributes"
]

# Load GFF3
with gzip.open("gencode.v48.annotation.gff3.gz", "rt", encoding="utf-8") as f:
    df = pd.read_csv(f, sep="\t", comment="#", names=columnas, header=None)

# Filter only genes
genes = df[df["type"] == "gene"]

# Create dictionary to count chromosomes
chrom_counts = {}

for chrom in genes["seqid"]:
    if chrom not in chrom_counts:
        chrom_counts[chrom] = 1
    else:
        chrom_counts[chrom] += 1

print(chrom_counts)
