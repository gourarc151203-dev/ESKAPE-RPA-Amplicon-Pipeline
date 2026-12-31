# 5. Configuration file

One config file per pathogen. Start from `configs/example_pipeline.cfg`.

## [general]
| Field | Meaning |
|-------|---------|
| pathogen | Name used in output file names |
| core_genome | Core genome FASTA of the target pathogen |
| output_dir | Folder for stage outputs and the checkpoint |
| log_dir | Folder for logs and progress files |
| threads | Present in the file but not used by the current script |
| parallel_jobs | Number of BLAST jobs run at the same time |

## [databases]
| Field | Meaning |
|-------|---------|
| spp_db | Genus database of the target pathogen (target species excluded) |
| bsi_db | BSI database |
| other_spp_dbs | Comma separated genus databases of the other five genera |

## [primer3]
| Field | Meaning |
|-------|---------|
| amplicon_min, amplicon_max | Product size range (150 and 300) |
| primer_min, primer_opt, primer_max | Primer length (27, 30, 35) |
| gc_min, gc_opt, gc_max | Primer GC percent (30, 50, 60) |
| config_path | Path to the `primer3_config` thermodynamic folder |
| primer3_path | Full path to the `primer3_core` executable |

## [thresholds]
| Field | Meaning |
|-------|---------|
| spp_qcovs | Stage 1 cutoff (100.0) |
| amplicon_qcovs | Present in the file but not used by the current script |

The Stage 4 rule (60% identity and 60% coverage) and the Stage 5 rule (30 bp) are set
inside `eskape_pipeline.py`.

## Running one pathogen

    python3 eskape_pipeline.py my_config.cfg

For an unattended run:

    nohup python3 eskape_pipeline.py my_config.cfg > /dev/null 2>&1 &

Use a different config for each pathogen, changing `pathogen`, `core_genome`,
`output_dir`, `spp_db` and `other_spp_dbs` (the other five genera).
