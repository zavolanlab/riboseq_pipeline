#!/usr/bin/env python

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# import needed (external) modules
# -----------------------------------------------------------------------------

from argparse import ArgumentParser, RawTextHelpFormatter
import sys
import os
import pysam
import json

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Main function
# -----------------------------------------------------------------------------

def main():
    """ Main function """

    __doc__ = ("Generate A-site and P-site profiles at CODON resolution along the WHOLE transcript "
               "(5'UTR, CDS and 3'UTR) using pre-calculated offsets. Codon 0 is the annotated start codon; "
               "5'UTR codons are negative, 3'UTR codons continue after the stop codon.")
    __version__ = "0.4"

    parser = ArgumentParser(
        description=__doc__,
        formatter_class=RawTextHelpFormatter
    )

    parser.add_argument(
        "--bam",
        dest="bam",
        help="Input bam file (sorted and indexed)",
        required=True,
        metavar="FILE"
    )

    parser.add_argument(
        "--cds_coordinates",
        dest="cds_coordinates",
        help="CDS coordinates tsv table (same file used for offset calculation)",
        required=True,
        metavar="FILE"
    )

    parser.add_argument(
        "--offset_json",
        dest="offset_json",
        help="JSON file with P-site offsets per read length",
        required=True,
        metavar="FILE"
    )

    parser.add_argument(
        "--outdir",
        dest="outdir",
        help="Output directory",
        required=True,
        metavar="FILE"
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        dest="verbose",
        default=False,
        required=False,
        help="Be verbose"
    )

    parser.add_argument(
        '--version',
        action='version',
        version=__version__
    )

    # _________________________________________________________________________
    # -------------------------------------------------------------------------
    # get the arguments
    # -------------------------------------------------------------------------
    try:
        options = parser.parse_args()
    except Exception:
        parser.print_help()
        sys.exit(1)

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(1)

    if options.verbose:
        sys.stdout.write(f"Creating output directory: {options.outdir}{os.linesep}")

    if not os.path.exists(options.outdir):
        os.makedirs(options.outdir)

    # _________________________________________________________________________
    # -------------------------------------------------------------------------
    # Load inputs
    # -------------------------------------------------------------------------
    if options.verbose:
        sys.stdout.write(f"Loading P-site offsets from: {options.offset_json}{os.linesep}")

    try:
        with open(options.offset_json, 'r') as f:
            alignment_offset = json.load(f)
    except FileNotFoundError:
        sys.stderr.write(f"Error: Offset JSON file not found at {options.offset_json}{os.linesep}")
        sys.exit(1)
    except json.JSONDecodeError:
        sys.stderr.write(f"Error: Could not decode JSON from {options.offset_json}{os.linesep}")
        sys.exit(1)

    if options.verbose:
        sys.stdout.write(f"Opening BAM file: {options.bam}{os.linesep}")

    bam = pysam.AlignmentFile(options.bam, "rb")
    references = set(bam.references)

    output_profile_file = os.path.join(options.outdir, "site_profiles_codon_utr_cds.tsv")
    if options.verbose:
        sys.stdout.write(f"Output will be written to: {output_profile_file}{os.linesep}")

    # _________________________________________________________________________
    # -------------------------------------------------------------------------
    # Generate A-site and P-site profiles at codon resolution
    # -------------------------------------------------------------------------

    with open(output_profile_file, 'w') as out_f:
        out_f.write("transcript_id\tcodon_position\ta_site_count\tp_site_count\n")

        if options.verbose:
            sys.stdout.write(f"Processing genes from: {options.cds_coordinates}{os.linesep}")

        with open(options.cds_coordinates) as cds_coordinates:
            for line in cds_coordinates:
                sp_line = line.strip().split("\t")
                if len(sp_line) < 4:
                    continue

                transcript_id = sp_line[0]
                cds_start = int(sp_line[2]) - 1
                cds_end = int(sp_line[3])

                if transcript_id not in references:
                    continue
                tx_len = bam.get_reference_length(transcript_id)

                p_site_counts = {}
                a_site_counts = {}

                # all reads on the transcript, including those entirely in the 5'UTR or 3'UTR
                for read in bam.fetch(transcript_id):
                    if read.is_reverse:
                        continue

                    read_len_str = str(read.query_length)

                    if read_len_str in alignment_offset:
                        offset = alignment_offset[read_len_str]
                        read_start = read.reference_start

                        p_site_abs = read_start + offset
                        a_site_abs = p_site_abs + 3

                        p_site_rel = p_site_abs - cds_start
                        a_site_rel = a_site_abs - cds_start

                        # keep P- and A-sites anywhere on the transcript (5'UTR, CDS, 3'UTR);
                        # codon = nt // 3 relative to the first nt of the start codon (negative in the 5'UTR)
                        if -cds_start <= p_site_rel < tx_len - cds_start:
                            p_site_codon = p_site_rel // 3
                            p_site_counts[p_site_codon] = p_site_counts.get(p_site_codon, 0) + 1

                        if -cds_start <= a_site_rel < tx_len - cds_start:
                            a_site_codon = a_site_rel // 3
                            a_site_counts[a_site_codon] = a_site_counts.get(a_site_codon, 0) + 1

                all_positions = sorted(set(a_site_counts) | set(p_site_counts))

                if not all_positions:
                    continue

                if options.verbose:
                    sys.stdout.write(f"  Writing codon profile for {transcript_id}{os.linesep}")

                for pos in all_positions:
                    out_f.write(f"{transcript_id}\t{pos}\t{a_site_counts.get(pos, 0)}\t{p_site_counts.get(pos, 0)}\n")

    bam.close()
    if options.verbose:
        sys.stdout.write(f"Codon profile generation complete.{os.linesep}")

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Call the Main function and catch Keyboard interrups
# -----------------------------------------------------------------------------

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        sys.stderr.write("User interrupt!" + os.linesep)
        sys.exit(0)
