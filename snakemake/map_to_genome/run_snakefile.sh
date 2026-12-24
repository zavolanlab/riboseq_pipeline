#!/bin/bash
mkdir -p logs/cluster_log
mkdir -p logs/local_log

snakemake \
--cluster-config cluster.json \
--cluster "sbatch --cpus-per-task={cluster.threads} --mem={cluster.mem} --qos={cluster.queue} --time={cluster.time} --job-name={cluster.name} -o {cluster.out} -p scicore" \
-j 100 \
--latency-wait 60 \
-p \
--rerun-incomplete \
--use-singularity \
--singularity-args "--bind /scicore:/scicore"
