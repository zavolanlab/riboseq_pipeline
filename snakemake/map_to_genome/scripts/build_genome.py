#!/usr/bin/env python
"""Join the rDNA repeat units and the repeat-masked genomes of one or more species into one genome with one annotation.

Usage: build_genome.py --genome mouse masked.fa.gz genes.gtf.gz rDNA.gb --genome human ... --fasta genome.fa --gtf genome.gtf

The rDNA unit of each species becomes the sequence <species>_rDNA, and its chromosomes become <species>_chr1 and so on.
The rDNA units come first. The genome and the annotation may come from UCSC, GENCODE or Ensembl: names of chromosomes (1, X,
MT) and of UCSC scaffolds (chr1_GL456210v1_random) are changed to those of GENCODE (chr1, chrX, chrM, GL456210.1).
Alternative versions of a region (UCSC names ending in _alt or _fix) are left out. The rDNA unit is read from a GenBank
file with its features; everything after the last transcribed region is annotated as intergenic spacer (IGS).
"""

import argparse
import gzip
import re

SPACERS = {"internal transcribed spacer 1": "ITS1", "internal transcribed spacer 2": "ITS2"}


def read(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def chromosome(species, name):
    """GENCODE-style name with the species as a prefix; None for alternative versions of a region."""
    if name.endswith(("_alt", "_fix")):
        return None
    scaffold = re.match(r"^chr(?:[0-9]+|X|Y|Un)_([A-Z]+[0-9]+)v([0-9]+)(?:_random)?$", name)
    if scaffold:
        name = "{}.{}".format(*scaffold.groups())
    elif re.match(r"^([0-9]+|X|Y)$", name):
        name = "chr" + name
    return "{}_{}".format(species, "chrM" if name == "MT" else name)


def rdna_unit(path):
    """Accession, sequence and transcribed regions [(name, start, end)] of a GenBank file; positions are 1-based."""
    accession, sequence, regions = None, [], []
    section, feature = None, None
    with open(path) as handle:
        for line in handle:
            if line.startswith("VERSION"):
                accession = line.split()[1]
            elif line.startswith(("FEATURES", "ORIGIN", "//")):
                section = line.split()[0]
            elif section == "ORIGIN":
                sequence.append("".join(line.split()[1:]))
            elif section == "FEATURES":
                if line[5] != " ":  # a new feature
                    feature = {"kind": line.split()[0], "place": line.split()[1], "text": ""}
                    regions.append(feature)
                elif feature:
                    feature["text"] += " " + line.strip()
    named = []
    for feature in regions:
        if feature["kind"] not in ("rRNA", "misc_RNA"):
            continue
        product = re.search(r'/product="([^"]+)"', feature["text"]).group(1)
        rrna = re.match(r"([0-9.]+S) ribosomal RNA", product)
        ets = re.search(r"([53])'\s?ETS", feature["text"])
        name = rrna.group(1) + " rRNA" if rrna else SPACERS.get(product) or ets.group(1) + "'ETS"
        start, end = map(int, feature["place"].split(".."))
        named.append((name, start, end))
    sequence = "".join(sequence).upper()
    named.append(("IGS", max(end for _, _, end in named) + 1, len(sequence)))
    return accession, sequence, named


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--genome", nargs=4, action="append", required=True, metavar=("NAME", "FASTA", "GTF", "RDNA"))
parser.add_argument("--fasta", required=True)
parser.add_argument("--gtf", required=True)
args = parser.parse_args()

names = set()
with open(args.fasta, "w") as fasta, open(args.gtf, "w") as gtf:
    for species, _, _, path in args.genome:
        accession, sequence, regions = rdna_unit(path)
        unit = species + "_rDNA"
        fasta.write(">{} {}\n".format(unit, accession))
        fasta.writelines(sequence[i:i + 60] + "\n" for i in range(0, len(sequence), 60))
        for region, start, end in regions:
            ident = "{}_{}".format(unit, region.replace(" ", "_").replace("'", ""))
            kind = "rRNA" if region.endswith("rRNA") else "rDNA_spacer"
            text = 'gene_id "{0}"; transcript_id "{0}"; gene_type "{1}"; gene_name "{2}"; transcript_type "{1}"; ' \
                   'transcript_name "{2}";'.format(ident, kind, region)
            for feature in ("transcript", "exon"):
                gtf.write("\t".join([unit, accession, feature, str(start), str(end), ".", "+", ".", text]) + "\n")
        print("{}: rDNA unit {}, {} nt, {}".format(species, accession, len(sequence), regions))
    for species, path, _, _ in args.genome:
        total = masked = left_out = 0
        with read(path) as handle:
            for line in handle:
                if line[0] == ">":
                    name = chromosome(species, line[1:].split()[0])
                    if name is None:
                        left_out += 1
                        continue
                    if name in names:
                        raise SystemExit("two sequences would be called " + name)
                    names.add(name)
                    line = ">" + name + "\n"
                elif name is None:
                    continue
                else:
                    total += len(line) - 1
                    masked += line.count("N")
                fasta.write(line)
        print("{}: {} nt in chromosomes, {:.1f}% N (repeats and gaps), {} alternative sequences left out".format(
            species, total, 100 * masked / total, left_out))
    for species, _, path, _ in args.genome:
        kept = dropped = 0
        with read(path) as handle:
            for line in handle:
                if line[0] == "#":
                    continue
                name, rest = line.split("\t", 1)
                name = chromosome(species, name)
                if name in names:
                    gtf.write(name + "\t" + rest)
                    kept += 1
                else:
                    dropped += 1
        print("{}: {} annotation lines, {} left out because their sequence is not in the genome".format(species, kept, dropped))
