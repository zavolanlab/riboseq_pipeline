# Riboseq pipeline

Ribo-seq pipeline of the Zavolan lab (Biozentrum, University of Basel).

## Requirements

* git
* conda (e.g. miniconda)
* singularity or apptainer
* Slurm Workload Manager

## Features

Pipeline for Ribo-Seq data. It consists of two snakemake workflows:
* prepare_annotation: Prepares the annotation files
* process_data: Processes the Ribo-Seq data

For each sample, process_data cleans the reads, removes reads of other RNAs (rRNA, tRNA, ...), maps the reads to the
transcripts with segemehl, keeps the uniquely mapped reads and determines the P-site offset of each read length. With these
offsets it writes:
* `counts/counts.tsv`: reads in the 5'UTR, CDS and 3'UTR of each transcript
* `periodicity/`: P-site reads around the start and stop codons (plots and tables)
* `codon_profiles/site_profiles_codon_utr_cds.tsv`: A-site and P-site reads per codon along the whole transcript
  (columns transcript_id, codon_position, a_site_count, p_site_count; codon 0 is the start codon, 5'UTR codons are negative)
* `transcripts.mapped.unique.a_site_profile.sorted.bam`: the reads moved to their A site
* `other_genes.counts.tsv`: reads per other RNA (rRNA, tRNA, ...)

Both workflows write a `README.md` in every folder they create. It says what the folder and its files contain, and which
input and settings were used.

Large intermediate files (cleaned reads, SAM files) are deleted once they are no longer needed. To keep them, add
`--notemp` to the snakemake command.

Read lengths without an offset are not counted. Reads on transcripts that are not in the CDS table (e.g. non-coding
transcripts) are kept in the BAM files but not counted.

## Installation

### Step 1: Download miniconda 3 installation file (if not already installed)

for Linux:
```
wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh
```

### Step 2: Install miniconda 3

Make sure that you run the 'bash' shell and execute:

for Linux:
```
bash Miniconda3-latest-Linux-x86_64.sh
```

### Step 3: Clone the repository

```
git clone https://github.com/zavolanlab/riboseq_pipeline.git
```

### Step 4: Create the conda environment

The environment has the versions the workflows are tested with: Python 3.10 and Snakemake 7.32.4. Snakemake 8 does not
have the `--cluster` option used by the run scripts.
```
conda env create -f riboseq_pipeline/environment.yml
```

Activate the environment
```
conda activate riboseq_pipeline
```

You can deactivate it later with
```
conda deactivate
```

Check if snakemake was installed properly
```
snakemake --version
```

## Configure pipeline

### Download annotation files

Go in the snakemake directory and create a new annotation directory
```
cd riboseq_pipeline/snakemake
mkdir annotation
cd annotation
```

Download an annotation file (e.g. gtf from ENSEMBL) and uncompress it
```
wget ftp://ftp.ensembl.org/pub/release-90/gtf/homo_sapiens/Homo_sapiens.GRCh38.90.chr.gtf.gz
gunzip Homo_sapiens.GRCh38.90.chr.gtf.gz
```

Download a chromosome sequences file (e.g. soft-masked fasta from ENSEMBL) and uncompress it
```
wget ftp://ftp.ensembl.org/pub/release-90/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
```

Then download the sequences of other RNAs whose reads should be removed, e.g. rRNAs from RefSeq, as a fasta file. Finally
copy or create a file with oligos.

### Cluster settings

The run scripts are configured for a Slurm cluster. The partition is set in the sbatch command of run_snakefile.sh
(`-p scicore`), and the queue (qos), time, memory and threads of each step in cluster.json. The folders that the
containers can read are given with `--bind` in run_snakefile.sh; they must include the folders with the annotation and
the samples.

### Configure and run workflows

As mentioned earlier two snakemake workflows are available. One that prepares the annotation files (e.g. generation of index files etc) and one that processes the Ribo-Seq data.

#### Prepare annotation workflow

First of all go to the 'snakemake/prepare_annotation' directory and fill in the 'config.yaml' file. To make sure that everything is configured properly create a dag of the workflow.

```
bash create_snakemake_flowchart.sh
```

And finally run the pipeline. This script is configured for the Slurm Workload Manager
```
nohup bash run_snakefile.sh &
```

#### Process data workflow

Once the prepare_annotation pipeline is complete you can move to the 'snakemake/process_data' directory. Copy or create a hard link of the Ribo-Seq samples you want to process in the 'samples' directory. Fill in the config.yaml file. 

If a sample has several FASTQ files (e.g. one per lane) or its files are elsewhere, list them in the entry of the sample.
They are read one after the other and don't need to be copied or merged:
```
  my_sample: {adapter: "GATCGGAAGAGCACA", minimum_quality: 20, quality_type: 33, trim_bases_5_prime: 5, reads: ["/path/L001.fastq.gz", "/path/L002.fastq.gz"]}
```

Create the dag
```
bash create_snakemake_flowchart.sh
```

And finally run the pipeline. This script is configured for the Slurm Workload Manager
```
nohup bash run_snakefile.sh &
```

## Read mapping

Reads are mapped with segemehl 0.3.4 (GPL-3.0-or-later). Earlier versions of this pipeline used segemehl 0.2.0, which is
free for non-commercial use only. Differences that matter here:
* Build the indexes again with the new version: run prepare_annotation before process_data.
* 0.3.4 also writes unmapped reads to its SAM output, tagged `NH:i:1` like uniquely mapped reads. The pipeline removes them
  right after mapping.
* `--briefcigar` keeps the CIGAR strings in the earlier format (M instead of = and X).

## Contributors

Original developers:
* Inayat Ullah Irshad ([samarnwinter](https://github.com/samarnwinter))
* Meric Ataman ([meric466](https://github.com/meric466))
