#!/usr/bin/env python
"""Sort a GTF file by position, compress and index it, so that IGV can show it without reading all of it.

IGV can't search a compressed and indexed file for gene names. The genes (and the regions of the rDNA units) therefore go to
a second, small file. There, their names start with the species, e.g. mouse_Actb and human_ACTB, because the search doesn't
tell capital from small letters. Genes of the first species are also found by their plain name.
"""

import argparse
import itertools
import os
import re

import pysam

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--gtf", required=True, help="GTF file; the lines of a sequence must stand together")
parser.add_argument("--out", required=True, help="sorted and compressed GTF file (.gtf.gz); its index is written next to it")
parser.add_argument("--genes", required=True, help="GTF file with the genes only")
parser.add_argument("--species", required=True, help="the first species")
args = parser.parse_args()

plain, seen = args.out[:-len(".gz")] + ".tmp", set()
with open(args.gtf) as handle, open(plain, "w") as out, open(args.genes, "w") as genes:
    for sequence, lines in itertools.groupby(handle, key=lambda line: line.split("\t", 1)[0]):
        if sequence in seen:
            raise SystemExit("the lines of {} don't stand together".format(sequence))
        seen.add(sequence)
        species = sequence[:-len("_rDNA")] if sequence.endswith("_rDNA") else sequence.split("_", 1)[0]
        for line in sorted(lines, key=lambda line: int(line.split("\t", 4)[3])):
            feature = line.split("\t", 3)[2]
            if feature != "gene":
                out.write(line)
            if feature == "gene" or (sequence.endswith("_rDNA") and feature == "transcript"):
                plain_name = re.search(r'gene_name "([^"]+)"', line).group(1)
                place = "\t".join(line.split("\t", 8)[:2] + ["gene"] + line.split("\t", 8)[3:8])
                genes.write('{}\tgene_name "{}_{}";{}\n'.format(place, species, plain_name, ' symbol "{}";'.format(plain_name) if species == args.species else ""))
pysam.tabix_compress(plain, args.out, force=True)
os.remove(plain)
pysam.tabix_index(args.out, preset="gff", force=True)
