#!/usr/bin/env python
"""Report where the reads of one sample come from: which species, and which kind of region.

Only the best-scoring alignments of a read count (STAR option --outSAMprimaryFlag AllBestScore marks them as primary).
Species: the genomes in which the read has a best-scoring alignment, e.g. "mouse", or "mouse+human" if it fits both
equally well. Region: the region of the middle of the read, on the strand of the read. If the best alignments of a read
lie in different regions, the first one in this list counts: rDNA regions, antisense to rDNA (reads from the opposite
strand of the rDNA unit, e.g. probes used to remove rRNA), mitochondrial, mRNA (exons of protein-coding transcripts), small
RNA gene, other RNA (exons of other transcripts), intron, antisense or intergenic.
"""

import argparse
import bisect
import collections
import gzip
import itertools
import json
import os
import re

import pysam

RDNA = ["18S rRNA", "5.8S rRNA", "28S rRNA", "5'ETS", "ITS1", "ITS2", "3'ETS", "IGS"]
REGIONS = RDNA + ["antisense to rDNA", "mitochondrial", "mRNA", "small RNA gene", "other RNA", "intron", "antisense or intergenic"]
RANK = {name: i for i, name in enumerate(REGIONS)}
SMALL = {"snRNA", "snoRNA", "scaRNA", "miRNA", "misc_RNA", "rRNA", "rRNA_pseudogene", "ribozyme", "sRNA", "scRNA", "vault_RNA", "Mt_rRNA", "Mt_tRNA"}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--sample", required=True)
parser.add_argument("--bam", required=True)
parser.add_argument("--gtf", required=True, help="annotation, compressed (.gtf.gz)")
parser.add_argument("--genes", required=True, help="GTF file with one line per gene")
parser.add_argument("--species", nargs="+", required=True, help="names of the genomes")
parser.add_argument("--trimming", required=True, help="JSON report of cutadapt")
parser.add_argument("--table", required=True, help="output: reads per species and region")
parser.add_argument("--reads", required=True, help="output: species and region of every mapped read")
args = parser.parse_args()


def annotated_segments(annotation, genes):
    """For each sequence and strand: sorted, non-overlapping segments (starts, regions), 0-based."""
    spans = collections.defaultdict(list)
    kind = re.compile(r'transcript_type "([^"]+)"')
    name = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(annotation, "rt") as handle, open(genes) as gene_handle:
        for line in itertools.chain(handle, gene_handle):
            sequence, _, feature, start, end, _, strand, _, text = line.split("\t", 8)
            if feature == "exon" and sequence.endswith("_rDNA"):
                region = name.search(text).group(1)
            elif feature == "exon":
                kind_name = kind.search(text).group(1)
                region = "mRNA" if kind_name == "protein_coding" else "small RNA gene" if kind_name in SMALL else "other RNA"
            elif feature == "gene" and not sequence.endswith("_rDNA"):
                region = "intron"  # exons are laid over it
            else:
                continue
            spans[sequence, strand].append((int(start) - 1, int(end), RANK[region]))
    segments = {}
    for key, items in spans.items():
        events = sorted([(start, 1, rank) for start, _, rank in items] + [(end, -1, rank) for _, end, rank in items])
        active, starts, ranks = [0] * len(REGIONS), [0], [None]
        for position, group in itertools.groupby(events, key=lambda event: event[0]):
            for _, change, rank in group:
                active[rank] += change
            rank = next((i for i, n in enumerate(active) if n), None)
            if rank != ranks[-1]:
                starts.append(position)
                ranks.append(rank)
        segments[key] = (starts, ranks)
    return segments


def region_rank(alignment, segments):
    sequence = alignment.reference_name
    if sequence.endswith("_chrM"):
        return RANK["mitochondrial"]
    if sequence.endswith("_rDNA") and alignment.is_reverse:
        return RANK["antisense to rDNA"]
    left = alignment.query_length // 2
    for start, end in alignment.get_blocks():  # the middle of the read, also in spliced alignments
        if left < end - start:
            break
        left -= end - start
    position = min(start + left, end - 1)
    strand = "-" if alignment.is_reverse else "+"
    starts, ranks = segments.get((sequence, strand), ([0], [None]))
    rank = ranks[bisect.bisect_right(starts, position) - 1]
    return RANK["antisense or intergenic"] if rank is None else rank


segments = annotated_segments(args.gtf, args.genes)
grouped = args.table + ".by_read.bam"
pysam.collate("-o", grouped, args.bam, args.table + ".collate")
counts, mapped = collections.Counter(), 0
with pysam.AlignmentFile(grouped) as bam, gzip.open(args.reads, "wt", 4) as out:
    out.write("read\tlength\tspecies\tregion\tbest_alignments\tmismatches\n")
    for read, alignments in itertools.groupby(bam, key=lambda alignment: alignment.query_name):
        best = [a for a in alignments if not a.is_secondary]
        found = {a.reference_name.rsplit("_rDNA", 1)[0] if a.reference_name.endswith("_rDNA") else a.reference_name.split("_", 1)[0] for a in best}
        species = "+".join(s for s in args.species if s in found)
        region = REGIONS[min(region_rank(a, segments) for a in best)]
        counts[species, region] += 1
        mapped += 1
        out.write("\t".join(map(str, (read, best[0].query_length, species, region, len(best), best[0].get_tag("nM")))) + "\n")
os.remove(grouped)

with open(args.trimming) as handle:
    trimming = json.load(handle)["read_counts"]
total, kept = trimming["input"], trimming["output"]
rows = [("-", "too short after trimming", total - kept), ("-", "not mapped", kept - mapped)]
rows += [(species, region, n) for (species, region), n in sorted(counts.items(), key=lambda item: (item[0][0], RANK[item[0][1]]))]
with open(args.table, "w") as out:
    out.write("sample\tspecies\tregion\treads\tpercent_of_reads\n")
    for species, region, n in rows:
        out.write("{}\t{}\t{}\t{}\t{:.3f}\n".format(args.sample, species, region, n, 100 * n / total))
