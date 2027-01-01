# 2. BSI database

The BSI database is used in Stage 5 to check that an amplicon does not match
organisms that cause bloodstream infections, or the human host.

## Contents
- More than 850 bloodstream infection pathogens.
- The human genome (cfDNA in plasma is mostly human).
- Source and selection criteria for the pathogen list: [FILL IN]

## Build notes
- All sequences were combined into a single FASTA.
- FASTA headers were truncated to 50 characters before building.
- The database was built WITHOUT `-parse_seqids`, because the combined file contains
  duplicate sequence IDs.
- The database must live on the Linux filesystem, not on an NTFS mount.

```bash
makeblastdb -in BSI_combined.fna -dbtype nucl -out BSI_blast_db
```

## Download
The prebuilt database is archived on Zenodo as `BSI_blast_db.tar.gz`
(BLAST+ 2.16.0): https://doi.org/10.5281/zenodo.25824839

    tar -xzf BSI_blast_db.tar.gz

Use the path to the extracted `BSI_blast_db` as `bsi_db` in the config file.
