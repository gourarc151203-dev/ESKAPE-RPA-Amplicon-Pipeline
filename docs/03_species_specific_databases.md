# 3. Species specific (SPP) databases

One database is built per ESKAPE genus. It is used for two checks:
- Stage 1 and Stage 4: is this gene or amplicon unique within its own genus?
- Stage 5: does this amplicon match any of the other five genera?

## Contents
- Each database contains other species of that genus, EXCLUDING the target pathogen.
  Example: the Klebsiella database holds other Klebsiella species but not
  Klebsiella pneumoniae.
- Five species were collected per genus and combined into one database.
- Species list per genus: [FILL IN]

## Build notes
- Species genomes were concatenated into one FASTA per genus.
- FASTA headers were truncated to 50 characters before building.
- Databases must live on the Linux filesystem, not on an NTFS mount.

```bash
makeblastdb -in Klebsiella_species_combined.fna -dbtype nucl -out Klebsiella_spp_blast_db
```

Databases produced: Enterococcus, Staphylococcus, Klebsiella, Acinetobacter,
Pseudomonas and Enterobacter.

## Download
The six prebuilt databases are archived on Zenodo as
`species_specific_blast_dbs.tar.gz` (BLAST+ 2.16.0):
https://doi.org/10.5281/zenodo.25824839

    tar -xzf species_specific_blast_dbs.tar.gz

Use the paths to the extracted databases as `spp_db` and `other_spp_dbs` in the config file.
