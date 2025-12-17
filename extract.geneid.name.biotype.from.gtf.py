'''
 python script to extract gene id, gene name, and gene biotype from ensembl gtf file
 input: ensembl gtf file
 output: gene id, gene name, and gene biotype
 usage: python extract_gene_info.py --gtf /path/to/ensembl.gtf --output /path/to/gene_info.tsv
 
 author: haibo liu
 date: 2025-12-17
 version: 1.0.0
 license: MIT
 copyright: 2025 Haibo Liu
'''
import pandas as pd
import numpy as np
import os
import re
import sys
import argparse

# parse arguments
parser = argparse.ArgumentParser()
parser.add_argument("--gtf", type=str, required=True, help="Ensembl GTF file")
parser.add_argument("--output", type=str, required=True, help="Output file")
args = parser.parse_args()

# read gtf file into pandas dataframe
# ignore comments and empty lines
# this is not memory efficient
# gtf = pd.read_csv(args.gtf, sep="\t", header=None, comment="#", skip_blank_lines=True)

# # only keep rows where feature type is gene
# gtf = gtf[gtf[2] == "gene"]

# # extract gene id, gene name, and gene biotype
# gtf[['gene_id', 'gene_name', 'gene_biotype']] = gtf[8].str.split(";", expand=True)

# # save output
# gtf.to_csv(args.output, index=False)


# memory efficient way to read gtf file
with open(args.gtf, "r") as f, open(args.output, "w") as f_out:
    for line in f:
        if line.startswith("#") or line.strip() == "":
            continue
        fields = line.strip().split("\t")
        if fields[2] != "gene":
            continue
        attributes = fields[8]
        # regex to extract gene id, gene name, and gene biotype
        gene_id = re.search(r"gene_id \"([^\"]+)\"", attributes).group(1)
        gene_name = re.search(r"gene_name \"([^\"]+)\"", attributes).group(1)
        gene_biotype = re.search(r"gene_biotype \"([^\"]+)\"", attributes).group(1)
        f_out.write(f"{gene_id}\t{gene_name}\t{gene_biotype}\n")

