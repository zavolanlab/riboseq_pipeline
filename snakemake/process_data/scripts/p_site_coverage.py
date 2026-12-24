#!/usr/bin/env python
"""Count the P sites at each position of the transcripts and write them as a bedGraph file.

A read counts at one position, the first nucleotide of its P site: its 5' end plus the P-site offset of its length. As in
count_reads.py, only reads on the + strand whose length has an offset are used. The counts are not normalised.
"""

import argparse
import collections
import json

import pysam

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--bam", required=True, help="uniquely mapped reads, sorted and indexed")
parser.add_argument("--p_site_offsets", required=True, help="JSON file with the offset of each read length")
parser.add_argument("--bedgraph", required=True)
args = parser.parse_args()

with open(args.p_site_offsets) as handle:
    offsets = {int(length): int(offset) for length, offset in json.load(handle).items()}

with pysam.AlignmentFile(args.bam) as bam, open(args.bedgraph, "w") as out:
    lengths = dict(zip(bam.references, bam.lengths))
    written = False
    for transcript in sorted(bam.references):  # bedGraphToBigWig wants the sequences in alphabetical order
        sites = collections.Counter()
        for read in bam.fetch(transcript):
            if not read.is_reverse and read.query_length in offsets:
                sites[read.reference_start + offsets[read.query_length]] += 1
        for position in sorted(sites):
            if position < lengths[transcript]:
                out.write("{}\t{}\t{}\t{}\n".format(transcript, position, position + 1, sites[position]))
                written = True
    if not written:  # a bigWig file can't be empty
        out.write("{}\t0\t1\t0\n".format(sorted(bam.references)[0]))
