#!/usr/bin/env python
"""Draw a random sample of reads from the FASTQ files (.gz) of one library, e.g. its lanes.

Every read of all files has the same chance to be drawn (reservoir sampling). The same seed gives the same reads.
With --number 0, all reads are kept and the files are simply joined.
"""

import argparse
import gzip
import random
import shutil
import subprocess

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--fastq", nargs="+", required=True)
parser.add_argument("--number", type=int, required=True)
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--out", required=True)
args = parser.parse_args()

if args.number == 0:
    with open(args.out, "wb") as out:
        for path in args.fastq:
            with open(path, "rb") as handle:
                shutil.copyfileobj(handle, out, 1 << 24)
    raise SystemExit(0)

random.seed(args.seed)
sample, seen = [], 0
for path in args.fastq:
    process = subprocess.Popen(["zcat", path], stdout=subprocess.PIPE, bufsize=1 << 20)
    for record in zip(*[process.stdout] * 4):
        seen += 1
        if len(sample) < args.number:
            sample.append(record)
        else:
            place = int(random.random() * seen)
            if place < args.number:
                sample[place] = record
    if process.wait():
        raise SystemExit("could not read " + path)
with gzip.open(args.out, "wb", 4) as out:
    for record in sample:
        out.writelines(record)
print("{} of {} reads drawn from {} file(s)".format(len(sample), seen, len(args.fastq)))
