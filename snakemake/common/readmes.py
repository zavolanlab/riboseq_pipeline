"""Write a README.md in every folder that a workflow creates.

Used by the write_readmes rule of all workflows. Only the standard library is needed.
"""

import datetime
import os
import subprocess

README = "README.md"

# file name (or ending, if it starts with "*") -> description
FILES = {
    # prepare_annotation
    "longest_pc_transcript_per_gene.gtf": "Selected transcripts, one per gene (GTF)",
    "longest_pc_transcript_per_gene.fa": "Sequences of the selected transcripts; the header holds the CDS coordinates",
    "longest_pc_transcript_per_gene.idx": "segemehl index of the selected transcripts",
    "other_RNAs_sequence.idx": "segemehl index of the other RNAs (rRNA, tRNA, ...)",
    "transcript_id_gene_id_CDS.tsv": "Transcript, gene, CDS start and CDS end (1-based, no header)",
    "transcript_id_gene_id_CDS.bed": "The same CDS coordinates in BED format (0-based)",
    "longest_pc_transcript_per_gene.fa.fai": "Index of the FASTA file: names and lengths of the transcripts",
    "longest_pc_transcript_per_gene.transcriptome.gtf": "5'UTR, CDS and 3'UTR in the coordinates of each transcript (first column = transcript ID), for IGV",
    # process_data
    "oligos_counts.txt": "Number of raw reads that contain each oligo of the oligos file",
    "overepressented_sequences_other.txt": "Reads that map to other RNAs: sequence and number of reads, most frequent first",
    "other_genes.counts.tsv": "Other RNA, reads on its strand, and reads on the opposite strand (each read is counted once, at its first reported hit)",
    "transcripts.mapped.unique.sorted.bam": "Reads that map to exactly one place in the transcripts, sorted",
    "transcripts.mapped.unique.sorted.bam.bai": "Index of the BAM file above",
    "transcripts.mapped.unique.a_site_profile.sorted.bam": "The same reads reduced to their A site (read lengths with an offset only)",
    "transcripts.mapped.unique.a_site_profile.sorted.bam.bai": "Index of the BAM file above",
    "transcripts.mapped.unique.p_sites.bigwig": "P sites per position of the transcripts (read lengths with an offset only, not normalised)",
    "read_length_histogram.pdf": "Length distribution of the uniquely mapped reads",
    "alignment_offset.json": "P-site offset of each read length: distance in nt from the read's 5' end to the first nt of the P site",
    "counts.tsv": "Reads per transcript with the P site in the 5'UTR, CDS and 3'UTR, and the CDS length",
    "periodicity_start.pdf": "P-site reads around the start codon, all read lengths with an offset",
    "periodicity_stop.pdf": "P-site reads around the end of the CDS, all read lengths with an offset",
    "Periodicity_Analysis_Start_Ribo_Seq.txt": "P-site position relative to the start codon (0 = first nt) and number of reads",
    "Periodicity_Analysis_Stop_Ribo_Seq.txt": "P-site position relative to the end of the CDS (0 = first nt after it) and number of reads",
    "site_profiles_codon_utr_cds.tsv": "A-site and P-site reads per codon (codon 0 = start codon, 5'UTR codons are negative)",
    "p_site_coverage.xml": "IGV session: P-site coverage of all samples on the transcripts",
    "alignments.xml": "IGV session: mapped reads of all samples on the transcripts",
    # map_to_genome
    "rDNA_and_masked_genome.fa": "rDNA repeat units, then the chromosomes with repeats masked as N. Names start with the species, e.g. `mouse_rDNA`, `mouse_chr1`",
    "rDNA_and_masked_genome.fa.fai": "Index of the FASTA file",
    "rDNA_and_masked_genome.gtf.gz": "Annotation of the genome above: regions of the rDNA units (18S, ITS1, ...) and all genes",
    "rDNA_and_masked_genome.gtf.gz.tbi": "Index of the GTF file",
    "rDNA_and_masked_genome.genes.gtf": "Genes only, for the search by gene name in IGV",
    "sampled_reads.fastq.gz": "Reads drawn at random from the FASTQ files of the sample, unchanged",
    "trimmed_reads.fastq.gz": "The same reads after removing the first bases and the 3' adapter",
    "trimming.json": "Report of cutadapt",
    "Aligned.sortedByCoord.out.bam": "Mapped reads, sorted. Reads that fit several places are listed at all of them",
    "Aligned.sortedByCoord.out.bam.bai": "Index of the BAM file above",
    "Log.final.out": "STAR: summary of the mapping",
    "Log.out": "STAR: messages and settings",
    "Log.progress.out": "STAR: progress",
    "SJ.out.tab": "STAR: splice junctions",
    "read_origin.tsv": "Number of reads by species and region of their best places",
    "read_origin_by_read.tsv.gz": "The same for every mapped read, one line per read",
    "genome_alignments.xml": "IGV session: genome, annotation and mapped reads of all samples",
}

# folder name -> title, text
FOLDERS = {
    "read_length": ("Read lengths", "Length distribution of the uniquely mapped reads."),
    "p_site_offsets": (
        "P-site offsets",
        "For each read length, the offset (10 to 16 nt) that puts the most reads on the first nucleotide of the start "
        "codon. Read lengths with too few reads at the start codon, or without a clear peak, have no offset and are "
        "left out of `counts/`, `periodicity/` and `codon_profiles/`."),
    "counts": ("Reads per transcript", "Number of reads in the 5'UTR, CDS and 3'UTR of each transcript, by P site."),
    "periodicity": ("Periodicity", "P-site reads around the start and the end of the CDS, summed over all transcripts."),
    "codon_profiles": ("Codon profiles", "A-site and P-site reads per codon along each transcript."),
    "igv_sessions": ("IGV sessions", ""),
    "genome": ("rDNA units and repeat-masked genomes", ""),
    "STAR_index": ("STAR index", ""),
}

IGV = ("Session files for the genome browser IGV. Open them in IGV with File > Open Session. They hold full paths to the "
       "files they show, so they work only where these paths exist, but they can be copied elsewhere.\n\n")


def pipeline_version(directory):
    """Commit of the pipeline, marked if there are uncommitted changes."""
    try:
        out = subprocess.run(["git", "-C", directory, "describe", "--always", "--dirty=, with uncommitted changes"],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True, check=True)
        return "commit " + out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown version"


def contents(folder):
    """Markdown table of the files and subfolders of a folder."""
    rows = []
    for name in sorted(os.listdir(folder)):
        if name == README or name.startswith("."):
            continue
        if os.path.isdir(os.path.join(folder, name)):
            rows.append("| `{}/` | {} |".format(name, FOLDERS.get(name, ("See its README.md",))[0]))
        else:
            rows.append("| `{}` | {} |".format(name, FILES.get(name, "")))
    if not rows:
        return "This folder is empty."
    return "\n".join(["| Name | What it is |", "| --- | --- |"] + rows)


def write(folder, title, text, footer, table=True):
    parts = ["# " + title, text]
    if table:
        parts.append("## Contents\n\n" + contents(folder))
    parts.append(footer)
    with open(os.path.join(folder, README), "w") as handle:
        handle.write("\n\n".join(parts) + "\n")


def footer(basedir):
    return "---\nWritten automatically by riboseq_pipeline ({}) on {}.".format(
        pipeline_version(basedir), datetime.date.today().isoformat())


def write_logs(config, foot):
    write(config["local_log"], "Step logs",
          "One log per step and sample, `<step>_<sample>.log`: the messages of the program that ran.", foot, table=False)
    write(config["cluster_log"], "Cluster logs",
          "One log per cluster job, `<step>.<wildcards>-<job ID>-<node>.out`: the messages of Snakemake and Slurm. "
          "Look here if a job failed without a message in the step log.", foot, table=False)


def write_prepare_annotation(config, basedir):
    foot = footer(basedir)
    text = ("Transcript sequences, CDS coordinates and segemehl indexes, made by the prepare_annotation workflow and used "
            "by process_data. For each gene, the transcript with the longest CDS in the input GTF was kept.\n\n"
            "Input:\n\n* genome: `{genome}`\n* annotation: `{gtf}`\n* other RNAs: `{other_RNAs_sequence}`").format(**config)
    write(config["output_dir"], "Annotation", text, foot)
    write_logs(config, foot)


def clipping(settings):
    """What was removed from the reads of a sample, in words."""
    text = "{} nt removed from the 5' end, 3' adapter `{}`".format(settings["trim_bases_5_prime"], settings["adapter"])
    if settings.get("trim_bases_3_prime"):
        text += ", {} nt removed before the adapter".format(settings["trim_bases_3_prime"])
    return text + (", poly(A) tail removed" if settings.get("trim_poly_a") else "")


def write_process_data(config, basedir, reads):
    """reads: dictionary of sample -> list of its FASTQ files."""
    foot = footer(basedir)
    out = config["output_dir"]
    for sample in config["sample"]:
        top = os.path.join(out, sample)
        for folder, _, _ in os.walk(top):
            if folder == top:
                continue
            name = os.path.basename(folder)
            title, text = FOLDERS.get(name, (name, "Additional files of this sample."))
            write(folder, "{}: {}".format(title, sample), text, foot)
        settings = config[sample]
        text = ("Ribo-seq reads of sample `{}`, cleaned, without reads of other RNAs, and mapped to one transcript per gene."
                "\n\nInput files:\n\n{}\n\nRead cleaning: {}; minimum base quality {}, minimum length 20 nt. After mapping "
                "to the transcripts, reads of at least {} nt were kept.").format(
                    sample, "\n".join("* `{}`".format(f) for f in reads[sample]), clipping(settings),
                    settings["minimum_quality"], settings.get("minimum_mapped_length", 20))
        write(top, "Sample " + sample, text, foot)
    write(os.path.join(out, "igv_sessions"), "IGV sessions: transcripts",
          IGV + "Both sessions show the transcripts themselves, one per gene, not the genome: each transcript is a sequence "
          "of its own, named by its transcript ID. Search for a gene name, e.g. Actb, to go to its transcript. The "
          "annotation track marks the CDS (thick) and the UTRs (thin). There is one track per sample; all FASTQ files of a "
          "sample (e.g. lanes) are merged. P-site coverage gives the number of reads whose P site starts at a position, not "
          "normalised; the P-site offsets are in `p_site_offsets/` of each sample.", foot)
    text = ("Results of the process_data workflow, one folder per sample. All sample folders have the same structure. "
            "`igv_sessions/` has session files to look at all samples in IGV."
            "\n\nSteps: remove the first bases, clip the 3' adapter, trim and filter by quality, remove reads that map to "
            "other RNAs (rRNA, tRNA, ...), map the rest to the transcripts with segemehl 0.3.4, keep uniquely mapped reads, "
            "find the P-site offset of each read length, then count reads and build profiles.")
    write(out, "Processed Ribo-seq samples", text, foot)
    write_logs(config, foot)


def write_map_to_genome(config, basedir, reads):
    """reads: dictionary of sample -> list of its FASTQ files."""
    foot = footer(basedir)
    out = config["output_dir"]
    number = config["reads_per_sample"]
    drawn = "{:,} reads were drawn at random".format(number) if number else "All reads were taken"
    genomes = "\n".join("* {}: genome `{genome}`, annotation `{gtf}`, rDNA unit `{rdna}`".format(species, **files)
                        for species, files in ((s, config["genomes"][s]) for s in config["species"]))
    text = ("Test of where the reads come from, made by the optional workflow map_to_genome. {} from each sample. Their "
            "first bases and 3' adapter were removed, and reads of at least {} nt were mapped with STAR 2.7.11b, end to end "
            "and with at most 10% mismatches, to the rDNA repeat units and the repeat-masked genomes of: {}. Reads from "
            "repeats, which include most tRNA and other small RNA genes, can't be placed in a masked genome.\n\n"
            "`read_origin.tsv` is the main table. For each sample, it gives the number of reads by species and region. "
            "`mouse+human`, for example, means that a read fits both species equally well.").format(
                drawn, config["minimum_length"], ", ".join(config["species"]))
    write(out, "Origin of the reads", text, foot)
    write(os.path.join(out, "genome"), "rDNA units and repeat-masked genomes",
          "One genome with the rDNA repeat unit and the repeat-masked chromosomes of each species, and its annotation. "
          "`STAR_index/` holds the STAR index.\n\nInput:\n\n" + genomes, foot)
    write(os.path.join(out, "genome", "STAR_index"), "STAR index",
          "Index of `rDNA_and_masked_genome.fa` with its annotation, made by STAR 2.7.11b.", foot, table=False)
    write(os.path.join(out, "igv_sessions"), "IGV sessions: rDNA and genome",
          IGV + "The session shows the rDNA units and the repeat-masked genomes, the annotation, and the mapped reads of all "
          "samples; all FASTQ files of a sample (e.g. lanes) are merged. It opens at the transcribed part of the rDNA unit of {0}. "
          "To go to a gene, search for its name (genes of {0}) or for the species and the name, e.g. {1}_ACTB.".format(
              config["species"][0], config["species"][-1]), foot)
    for sample in config["sample"]:
        write(os.path.join(out, sample), "Sample " + sample,
              "{} from all input files of the sample:\n\n{}\n\nRead clipping: {}.".format(
                  drawn, "\n".join("* `{}`".format(f) for f in reads[sample]), clipping(config[sample])), foot)
    write_logs(config, foot)
