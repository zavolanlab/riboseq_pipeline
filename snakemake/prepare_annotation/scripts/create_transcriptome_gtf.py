#!/usr/bin/env python
"""Write the annotation of the selected transcripts in the coordinates of the transcripts.

Each transcript is a sequence of its own in the transcript FASTA file. In this GTF file, the first column is therefore the
transcript ID, and all features are on the + strand: the transcript, one exon (exon borders are left out), 5'UTR, start
codon, CDS, stop codon and 3'UTR. As usual in GTF files, the CDS doesn't include the stop codon. It is used to show the
transcripts in a genome browser.
"""

import argparse
import re

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--gtf", required=True, help="selected transcripts, genome coordinates")
parser.add_argument("--fai", required=True, help="index of the transcript FASTA file, for the transcript lengths")
parser.add_argument("--cds", required=True, help="table of transcript, gene, CDS start and end (1-based)")
parser.add_argument("--out", required=True)
args = parser.parse_args()

genes = {}
with open(args.gtf) as handle:
    for line in handle:
        if line.split("\t", 3)[2:3] == ["transcript"]:
            text = line.split("\t")[8]
            transcript = re.search(r'transcript_id "([^"]+)"', text).group(1)
            name = re.search(r'gene_name "([^"]+)"', text)
            genes[transcript] = name.group(1) if name else re.search(r'gene_id "([^"]+)"', text).group(1)
cds = {}
with open(args.cds) as handle:
    for line in handle:
        transcript, gene, start, end = line.split()
        cds[transcript] = (gene, int(start), int(end))

with open(args.fai) as handle, open(args.out, "w") as out:
    for line in handle:
        transcript, length = line.split("\t")[0], int(line.split("\t")[1])
        if transcript not in cds:
            continue
        gene, start, end = cds[transcript]
        stop = min(end + 3, length)
        text = 'gene_id "{}"; transcript_id "{}"; gene_name "{}"; transcript_name "{}";'.format(gene, transcript, genes[transcript], genes[transcript])
        for feature, first, last in (("transcript", 1, length), ("exon", 1, length), ("five_prime_UTR", 1, start - 1),
                                     ("start_codon", start, start + 2), ("CDS", start, end),
                                     ("stop_codon", end + 1, stop), ("three_prime_UTR", stop + 1, length)):
            if last >= first:
                frame = "0" if feature == "CDS" else "."
                out.write("\t".join([transcript, "riboseq_pipeline", feature, str(first), str(last), ".", "+", frame, text]) + "\n")
