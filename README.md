# [Comprehensive assignment of viral replication strategies in metagenomic sequences with RepliDec and RepliDecPlus] — Statistical Analysis & Scripts

Code and statistical analysis scripts accompanying the manuscript **"[Comprehensive assignment of viral replication strategies in metagenomic sequences with RepliDec and RepliDecPlus]"** ([Peng et al., 2026]).

## Overview

This repository contains the scripts used for benchmarking, statistical analysis, and figure generation in the study.

## Repository Structure

```text
├── fragmented_viral_genome_simulation.sh                 # Fragmentation of viral genomes across varying lengths to evaluate contig-length sensitivity
├── preprocessing_mapping_quantification_IBD_studies.sh   # Quality control, host decontamination, read mapping, and abundance quantification for the Norman et al. and Stockdale et al. IBD cohorts
├── replication_tools_benchmarking.py                     # Systematic performance benchmarking of six bacteriophage replication cycle prediction tools
├── simulating_test_dataset.sh                            # Generation of simulated metagenomic phage assemblies for downstream benchmarking
└── statistics_of_IBD_studies_and_jitter_plot.R           # Statistical modeling and visualization (jitter plots) of phage replication cycle abundance across IBD cohorts
└── README.md
