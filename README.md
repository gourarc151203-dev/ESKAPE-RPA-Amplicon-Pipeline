# ESKAPE RPA Amplicon Pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25824839.svg)](https://doi.org/10.5281/zenodo.25824839)

A config-driven pipeline for discovering genes that are unique to each ESKAPE pathogen and turning them into RPA primer targets. It is aimed at detecting pathogen cell-free DNA (cfDNA) in bloodstream infections, with the potential to identify the causative organism directly from blood. Candidate genes are filtered by sequential BLAST searches against related species, bloodstream pathogens and the human genome. The unique gene sets were checked for novelty against the published literature, and the candidate genes were highly specific to each pathogen.

Primer lengths (27 to 35 nt) follow standard RPA design conventions, and final candidates are intended for wet lab validation.

Target pathogens: Enterococcus faecium, Staphylococcus aureus, Klebsiella pneumoniae,
Acinetobacter baumannii, Pseudomonas aeruginosa and Enterobacter spp.

## Idea

Instead of searching for one specific gene, primers are designed across every core
gene, and each resulting amplicon is filtered with sequential BLAST searches. This
can recover diverged regions inside otherwise conserved genes, which window or
gene-level subtraction methods miss.

Design constraints: amplicon size 150 to 300 bp (matches cfDNA fragment length),
primer size 27 to 35 bp, chromosomal targets only.

## Pipeline

| Stage | What it does | Discard rule |
|-------|--------------|--------------|
| 1 | BLAST each core gene against the target genus database (target species excluded) | max query coverage = 100% |
| 2 | Primer3 design on surviving genes, thermodynamic values recorded | none |
| 3 | Extract amplicons and remove duplicates | duplicate sequence |
| 4 | BLAST each amplicon against the target genus database (uniqueness check) | identity >= 60% AND query coverage >= 60% |
| 5 | BLAST each amplicon against the BSI database, then the five other genus databases (cross-reactivity check) | any single alignment longer than 30 bp |

BLAST settings for every run: `blastn -task blastn-short -word_size 7 -dust no`,
with no limit on target sequences or HSPs.

The 30 bp rule in Stage 5 reflects that a primer needs a continuous stretch of
complementarity to bind, so many short scattered matches are not a cross-reactivity risk.

## Features

- One script, one config file per pathogen
- Parallel BLAST jobs (`parallel_jobs` in the config)
- Checkpoint and resume: stop the run and start it again with the same command
- Built for unattended runs (for example with `nohup`): a progress file and a stage
  status file in the log folder show whether the run is moving forward

## Requirements

- Python 3.7 or later with Biopython
- BLAST+ (`blastn`)
- Primer3 2.6.1 (`primer3_core`) and its `primer3_config` thermodynamic folder

Create the environment with:

    conda env create -f environment.yml

## Usage

1. Build the databases (see `docs/`).
2. Copy `configs/example_pipeline.cfg`, then edit the paths for your system.
3. Run:

        python3 eskape_pipeline.py my_config.cfg

Monitor a running job:

    cat <log_dir>/<Pathogen>_progress.txt
    cat <log_dir>/<Pathogen>_stage_status.txt

## Output (in the pathogen output folder)

- `stage1_surviving_genes.fna`, `stage1_results.tsv`
- `stage2_all_primers.csv` (primer pairs, amplicons, thermodynamic values)
- `stage3_amplicons_deduped.csv`
- `stage4_spp_survivors.csv`
- `stage5_final.csv` (final specific amplicons)
- `checkpoint.json`

## Data

The BLAST databases and core genome sequences used by the pipeline are archived on
Zenodo: https://doi.org/10.5281/zenodo.25824839

Download the archives and `checksums_sha256.txt` into one folder, then verify and extract:

    sha256sum -c checksums_sha256.txt
    tar -xzf BSI_blast_db.tar.gz
    tar -xzf species_specific_blast_dbs.tar.gz
    tar -xzf core_genome_sequences.tar.gz

Keep the databases on a Linux filesystem and point the config file to them.
Databases were built and tested with BLAST+ 2.16.0.

## Documentation

- `docs/01_core_genome_preparation.md`
- `docs/02_bsi_database.md`
- `docs/03_species_specific_databases.md`

## Notes

- BLAST databases must be on a Linux filesystem, not an NTFS mount.
- Final candidates should be confirmed by NCBI BLAST and wet lab validation.

## Author

Gourav Kashyap (gourarc151203@gmail.com)

## License

MIT, see the LICENSE file.
