# 1. Core genome preparation

The pipeline needs one core genome FASTA per target pathogen. Each file holds the
nucleotide sequence of every core gene, one record per gene.

## Source genomes
- Clinically acquired genomes were collected from five NCBI BioProjects.
- Genomes per pathogen (Roary input):
  - Acinetobacter baumannii: 109
  - Enterobacter spp.: 50
  - Enterococcus faecium: 21
  - Klebsiella pneumoniae: 23
  - Pseudomonas aeruginosa: 93
  - Staphylococcus aureus: 66

## Annotation and core gene calling
1. Each genome was annotated with Prokka.
2. The annotated genomes were passed to Roary to identify the core genome.
3. Core genes were defined as genes present in at least 95% of the genomes.
4. The core gene nucleotide sequences used as pipeline input were extracted into one FASTA per pathogen, named
   `<Pathogen>_core_genome_sequences.fna`.

## Output used by the pipeline
One FASTA per pathogen: Enterococcus faecium, Staphylococcus aureus,
Klebsiella pneumoniae, Acinetobacter baumannii, Pseudomonas aeruginosa and
Enterobacter spp. This file is the `core_genome` entry in the config file.

## Download
The core genome FASTA files are archived on Zenodo as `core_genome_sequences.tar.gz`:
https://doi.org/10.5281/zenodo.25824839
