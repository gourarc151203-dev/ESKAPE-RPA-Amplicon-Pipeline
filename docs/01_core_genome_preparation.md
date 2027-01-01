# 1. Core genome preparation

The pipeline needs one core genome FASTA per target pathogen. Each file holds the
nucleotide sequence of every core gene, one record per gene.

## Source genomes
- Clinically acquired genomes were collected from five NCBI BioProjects per pathogen.
- BioProject accessions: [FILL IN]
- Number of genomes per pathogen: [FILL IN]

## Annotation and core gene calling
1. Each genome was annotated with Prokka.
2. The annotated genomes were passed to Roary to identify the core genome.
3. Roary core gene threshold used: [FILL IN, for example 99%]
4. The core gene nucleotide sequences were written to one FASTA per pathogen, named
   `<Pathogen>_core_genome_sequences.fna`.

## Output used by the pipeline
One FASTA per pathogen: Enterococcus faecium, Staphylococcus aureus,
Klebsiella pneumoniae, Acinetobacter baumannii, Pseudomonas aeruginosa and
Enterobacter spp. This file is the `core_genome` entry in the config file.

## Download
The core genome FASTA files are archived on Zenodo as `core_genome_sequences.tar.gz`:
https://doi.org/10.5281/zenodo.25824839
