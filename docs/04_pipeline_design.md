# 4. Pipeline design

`eskape_pipeline.py` runs five stages in order. Each stage reads the output of the
previous one. Every stage supports checkpoint and resume.

## BLAST settings (all stages)

    blastn -task blastn-short -word_size 7 -dust no -num_threads 1

- `-word_size 7` and `-dust no` are used because the default word size of 11 misses
  real short hits.
- No `-max_target_seqs` or `-max_hsps` limit is set, because limits cause missed hits.
- Many BLAST jobs run at the same time (`parallel_jobs`), each with one thread.

## Stage 1: gene filter against the genus database
Each core gene is BLASTed against the genus database (target species excluded).
A gene is discarded if its maximum query coverage reaches 100%. Genes that align
completely to another species of the same genus are not diverged enough to give
specific amplicons. Genes below 100% are kept for primer design.

## Stage 2: primer design with Primer3
Primer3 runs on every surviving gene with these settings:

| Setting | Value |
|---------|-------|
| Primer size (min / optimum / max) | 27 / 30 / 35 nt |
| GC content (min / optimum / max) | 30 / 50 / 60 % |
| Product size | 150 to 300 bp |
| Thermodynamic alignment | on |
| Pairs returned per gene | up to 10000 |

For every primer pair the output records primer sequences, amplicon sequence and size,
Tm, GC%, and the thermodynamic values: self-complementarity, 3' self-complementarity
and hairpin for each primer, plus pair complementarity and pair 3' complementarity.
Each pair gets a sequential unique ID.

## Stage 3: deduplication
Identical amplicon sequences from different primer pairs are collapsed to one record.
The count before and after is written to the log.

## Stage 4: uniqueness check
Each amplicon is BLASTed against the genus database. An amplicon is discarded if any
single hit has identity >= 60% AND query coverage >= 60%.

## Stage 5: cross-reactivity check
Each surviving amplicon is BLASTed against the BSI database, then against the five
other genus databases, one at a time. An amplicon is discarded at the first database
where any single alignment is longer than 30 bp. This rule reflects that a primer
needs a continuous stretch of complementarity to bind and extend, so many short
scattered matches are not counted as a cross-reactivity risk.

## Monitoring and resume
- `checkpoint.json` in the output folder records processed items. Progress is saved in
  batches, so after an interruption a few recent items may be repeated.
- The log folder holds a timestamped log, a `<Pathogen>_progress.txt` file with the
  current stage and counts, and a `<Pathogen>_stage_status.txt` file with the time each
  stage started and finished.
- To resume, run the same command again.
