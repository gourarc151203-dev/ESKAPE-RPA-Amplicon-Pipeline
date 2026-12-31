import os
import sys
import json
import csv
import subprocess
import configparser
import logging
import threading
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed
from Bio import SeqIO

if len(sys.argv) != 2:
    print("Usage: python3 eskape_pipeline.py <config_file>")
    sys.exit(1)

cfg = configparser.ConfigParser()
cfg.read(sys.argv[1])

PATHOGEN        = cfg['general']['pathogen']
CORE_GENOME     = cfg['general']['core_genome']
OUTPUT_DIR      = cfg['general']['output_dir']
LOG_DIR         = cfg['general']['log_dir']
PARALLEL_JOBS   = int(cfg['general']['parallel_jobs'])

SPP_DB          = cfg['databases']['spp_db']
BSI_DB          = cfg['databases']['bsi_db']
OTHER_SPP_DBS   = [x.strip() for x in cfg['databases']['other_spp_dbs'].split(',')]

AMPLICON_MIN    = int(cfg['primer3']['amplicon_min'])
AMPLICON_MAX    = int(cfg['primer3']['amplicon_max'])
PRIMER_MIN      = int(cfg['primer3']['primer_min'])
PRIMER_OPT      = int(cfg['primer3']['primer_opt'])
PRIMER_MAX      = int(cfg['primer3']['primer_max'])
GC_MIN          = float(cfg['primer3']['gc_min'])
GC_OPT          = float(cfg['primer3']['gc_opt'])
GC_MAX          = float(cfg['primer3']['gc_max'])
P3_CONFIG       = cfg['primer3']['config_path']
P3_BINARY       = cfg['primer3']['primer3_path']

SPP_QCOVS       = float(cfg['thresholds']['spp_qcovs'])

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

timestamp  = datetime.now().strftime("%Y%m%d_%H%M%S")
log_file   = os.path.join(LOG_DIR, f"{PATHOGEN}_{timestamp}.log")
prog_file  = os.path.join(LOG_DIR, f"{PATHOGEN}_progress.txt")
stage_file = os.path.join(LOG_DIR, f"{PATHOGEN}_stage_status.txt")

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s  %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S',
    handlers=[logging.FileHandler(log_file)]
)
log = logging.getLogger()

STAGE1_FASTA    = os.path.join(OUTPUT_DIR, "stage1_surviving_genes.fna")
STAGE1_TSV      = os.path.join(OUTPUT_DIR, "stage1_results.tsv")
STAGE2_CSV      = os.path.join(OUTPUT_DIR, "stage2_all_primers.csv")
STAGE3_CSV      = os.path.join(OUTPUT_DIR, "stage3_amplicons_deduped.csv")
STAGE4_CSV      = os.path.join(OUTPUT_DIR, "stage4_spp_survivors.csv")
STAGE5_CSV      = os.path.join(OUTPUT_DIR, "stage5_final.csv")
CHECKPOINT_FILE = os.path.join(OUTPUT_DIR, "checkpoint.json")

write_lock     = threading.Lock()
BATCH_SIZE     = 100

def update_progress(stage, done, total, survived, eliminated):
    with open(prog_file, 'w') as f:
        f.write(f"Updated    : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Stage      : {stage}\n")
        f.write(f"Processed  : {done}/{total}\n")
        f.write(f"Survived   : {survived}\n")
        f.write(f"Eliminated : {eliminated}\n")
        f.write(f"Remaining  : {total - done}\n")

def update_stage_status(stage, status):
    now = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    with open(stage_file, 'a') as f:
        f.write(f"{now}  {stage}  {status}\n")

def load_checkpoint():
    if os.path.exists(CHECKPOINT_FILE):
        with open(CHECKPOINT_FILE) as f:
            return json.load(f)
    return {
        "stage1_complete": False,
        "stage1_processed": [],
        "stage2_complete": False,
        "stage2_processed": [],
        "stage3_complete": False,
        "stage4_complete": False,
        "stage4_processed": [],
        "stage5_complete": False,
        "stage5_processed": []
    }

def save_checkpoint(chk):
    with open(CHECKPOINT_FILE, 'w') as f:
        json.dump(chk, f)

def blast_sequence(seq_id, sequence, db_path):
    tmp = f"/tmp/blast_{seq_id}_{os.getpid()}_{threading.get_ident()}.fna"
    with open(tmp, 'w') as f:
        f.write(f">{seq_id}\n{sequence}\n")
    cmd = [
        "blastn", "-task", "blastn-short",
        "-query", tmp,
        "-db", db_path,
        "-word_size", "7", "-dust", "no",
        "-outfmt", "6 qseqid sseqid pident qcovs length",
        "-num_threads", "1"
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    try:
        os.remove(tmp)
    except Exception:
        pass
    hits = []
    for line in result.stdout.strip().split('\n'):
        if not line:
            continue
        parts = line.split('\t')
        if len(parts) < 5:
            continue
        try:
            hits.append((float(parts[2]), float(parts[3]), int(parts[4])))
        except ValueError:
            continue
    return hits

# ── STAGE 1 ──────────────────────────────────────────────────────────────────

def process_gene_stage1(record):
    gene_id   = record.id
    hits      = blast_sequence(gene_id, str(record.seq), SPP_DB)
    max_qcovs = max((h[1] for h in hits), default=0.0)
    status    = "eliminated" if max_qcovs >= SPP_QCOVS else "survived"
    return gene_id, str(record.seq), max_qcovs, status

def run_stage1(chk):
    update_stage_status("STAGE1", "STARTED")
    log.info("STAGE 1 START — SPP DB Gene Filter")

    all_genes = list(SeqIO.parse(CORE_GENOME, 'fasta'))
    total     = len(all_genes)
    processed = set(chk['stage1_processed'])

    log.info(f"Total genes: {total} | Already processed: {len(processed)}")

    tsv_fh   = open(STAGE1_TSV,   'a' if processed else 'w')
    fasta_fh = open(STAGE1_FASTA, 'a' if processed else 'w')
    if not processed:
        tsv_fh.write("gene_id\tmax_qcovs\tstatus\n")

    survived   = 0
    eliminated = 0
    done_count = len(processed)
    batch      = []

    pending = [r for r in all_genes if r.id not in processed]

    with ThreadPoolExecutor(max_workers=PARALLEL_JOBS) as executor:
        futures = {executor.submit(process_gene_stage1, r): r for r in pending}
        for future in as_completed(futures):
            gene_id, seq, max_qcovs, status = future.result()

            with write_lock:
                if status == 'survived':
                    fasta_fh.write(f">{gene_id}\n{seq}\n")
                    fasta_fh.flush()
                    survived += 1
                else:
                    eliminated += 1

                tsv_fh.write(f"{gene_id}\t{max_qcovs}\t{status}\n")
                tsv_fh.flush()

                batch.append(gene_id)
                done_count += 1

                if len(batch) >= BATCH_SIZE:
                    chk['stage1_processed'].extend(batch)
                    save_checkpoint(chk)
                    batch = []
                    update_progress("STAGE1", done_count, total, survived, eliminated)
                    log.info(f"STAGE1 progress: {done_count}/{total} | survived={survived} | eliminated={eliminated}")

    if batch:
        chk['stage1_processed'].extend(batch)
        save_checkpoint(chk)

    tsv_fh.close()
    fasta_fh.close()

    chk['stage1_complete'] = True
    save_checkpoint(chk)

    update_progress("STAGE1", total, total, survived, eliminated)
    update_stage_status("STAGE1", f"COMPLETE — survived={survived} eliminated={eliminated}")
    log.info(f"STAGE 1 COMPLETE — Survived: {survived} | Eliminated: {eliminated}")
    return survived

# ── STAGE 2 ──────────────────────────────────────────────────────────────────

def run_primer3(gene_id, sequence):
    input_str = (
        f"SEQUENCE_ID={gene_id}\n"
        f"SEQUENCE_TEMPLATE={sequence}\n"
        f"PRIMER_TASK=generic\n"
        f"PRIMER_PICK_LEFT_PRIMER=1\n"
        f"PRIMER_PICK_RIGHT_PRIMER=1\n"
        f"PRIMER_MIN_SIZE={PRIMER_MIN}\n"
        f"PRIMER_OPT_SIZE={PRIMER_OPT}\n"
        f"PRIMER_MAX_SIZE={PRIMER_MAX}\n"
        f"PRIMER_MIN_GC={GC_MIN}\n"
        f"PRIMER_OPT_GC_PERCENT={GC_OPT}\n"
        f"PRIMER_MAX_GC={GC_MAX}\n"
        f"PRIMER_PRODUCT_SIZE_RANGE={AMPLICON_MIN}-{AMPLICON_MAX}\n"
        f"PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=1\n"
        f"PRIMER_THERMODYNAMIC_PARAMETERS_PATH={P3_CONFIG}\n"
        f"PRIMER_NUM_RETURN=10000\n"
        f"=\n"
    )
    result = subprocess.run(
        [P3_BINARY],
        input=input_str,
        capture_output=True,
        text=True
    )
    pairs = {}
    for line in result.stdout.strip().split('\n'):
        if '=' not in line:
            continue
        key, _, val = line.partition('=')
        key = key.strip()
        val = val.strip()
        if '_LEFT_' in key or '_RIGHT_' in key or '_PAIR_' in key:
            parts = key.split('_')
            try:
                idx = int(parts[2] if parts[1] in ('LEFT', 'RIGHT', 'PAIR') else parts[3])
            except (IndexError, ValueError):
                continue
            if idx not in pairs:
                pairs[idx] = {}
            pairs[idx][key] = val
    return pairs

def extract_amplicon(sequence, left_pos, product_size):
    return sequence[left_pos:left_pos + product_size]

def run_stage2(chk):
    update_stage_status("STAGE2", "STARTED")
    log.info("STAGE 2 START — Primer3 Design")

    surviving_genes = list(SeqIO.parse(STAGE1_FASTA, 'fasta'))
    total           = len(surviving_genes)
    processed       = set(chk['stage2_processed'])

    log.info(f"Surviving genes: {total} | Already processed: {len(processed)}")

    fieldnames = [
        'primer_id', 'gene_id',
        'primer_left', 'primer_right',
        'amplicon_seq', 'amplicon_size',
        'tm_left', 'tm_right',
        'gc_left', 'gc_right',
        'self_any_th_left', 'self_end_th_left', 'hairpin_th_left',
        'self_any_th_right', 'self_end_th_right', 'hairpin_th_right',
        'pair_any_th', 'pair_end_th'
    ]

    csv_fh = open(STAGE2_CSV, 'a' if processed else 'w', newline='')
    writer = csv.DictWriter(csv_fh, fieldnames=fieldnames)
    if not processed:
        writer.writeheader()

    primer_counter = 0
    if processed and os.path.exists(STAGE2_CSV):
        with open(STAGE2_CSV) as f:
            primer_counter = sum(1 for _ in f) - 1

    done_count = len(processed)

    for record in surviving_genes:
        gene_id = record.id
        if gene_id in processed:
            continue

        sequence = str(record.seq)
        pairs    = run_primer3(gene_id, sequence)
        pairs_written = 0

        for pair_idx in sorted(pairs.keys()):
            p = pairs[pair_idx]
            try:
                left_seq  = p.get(f'PRIMER_LEFT_{pair_idx}_SEQUENCE', '')
                right_seq = p.get(f'PRIMER_RIGHT_{pair_idx}_SEQUENCE', '')
                left_pos  = int(p.get(f'PRIMER_LEFT_{pair_idx}', '0,0').split(',')[0])
                prod_size = int(p.get(f'PRIMER_PAIR_{pair_idx}_PRODUCT_SIZE', '0'))
                if not left_seq or not right_seq or prod_size == 0:
                    continue
                amplicon = extract_amplicon(sequence, left_pos, prod_size)
                primer_counter += 1
                writer.writerow({
                    'primer_id'         : str(primer_counter),
                    'gene_id'           : gene_id,
                    'primer_left'       : left_seq,
                    'primer_right'      : right_seq,
                    'amplicon_seq'      : amplicon,
                    'amplicon_size'     : prod_size,
                    'tm_left'           : p.get(f'PRIMER_LEFT_{pair_idx}_TM', ''),
                    'tm_right'          : p.get(f'PRIMER_RIGHT_{pair_idx}_TM', ''),
                    'gc_left'           : p.get(f'PRIMER_LEFT_{pair_idx}_GC_PERCENT', ''),
                    'gc_right'          : p.get(f'PRIMER_RIGHT_{pair_idx}_GC_PERCENT', ''),
                    'self_any_th_left'  : p.get(f'PRIMER_LEFT_{pair_idx}_SELF_ANY_TH', ''),
                    'self_end_th_left'  : p.get(f'PRIMER_LEFT_{pair_idx}_SELF_END_TH', ''),
                    'hairpin_th_left'   : p.get(f'PRIMER_LEFT_{pair_idx}_HAIRPIN_TH', ''),
                    'self_any_th_right' : p.get(f'PRIMER_RIGHT_{pair_idx}_SELF_ANY_TH', ''),
                    'self_end_th_right' : p.get(f'PRIMER_RIGHT_{pair_idx}_SELF_END_TH', ''),
                    'hairpin_th_right'  : p.get(f'PRIMER_RIGHT_{pair_idx}_HAIRPIN_TH', ''),
                    'pair_any_th'       : p.get(f'PRIMER_PAIR_{pair_idx}_COMPL_ANY_TH', ''),
                    'pair_end_th'       : p.get(f'PRIMER_PAIR_{pair_idx}_COMPL_END_TH', ''),
                })
                pairs_written += 1
            except Exception:
                continue

        csv_fh.flush()
        chk['stage2_processed'].append(gene_id)
        done_count += 1

        if done_count % BATCH_SIZE == 0:
            save_checkpoint(chk)
            update_progress("STAGE2", done_count, total, primer_counter, 0)
            log.info(f"STAGE2 progress: {done_count}/{total} genes | primers so far={primer_counter}")

    save_checkpoint(chk)
    csv_fh.close()

    chk['stage2_complete'] = True
    save_checkpoint(chk)

    update_stage_status("STAGE2", f"COMPLETE — total primers={primer_counter}")
    log.info(f"STAGE 2 COMPLETE — Total primer pairs: {primer_counter}")
    return primer_counter

# ── STAGE 3 ──────────────────────────────────────────────────────────────────

def run_stage3(chk):
    update_stage_status("STAGE3", "STARTED")
    log.info("STAGE 3 START — Amplicon Deduplication")

    seen_seqs = set()
    deduped   = []
    total_raw = 0

    with open(STAGE2_CSV, newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            total_raw += 1
            amp_seq = row['amplicon_seq']
            if amp_seq not in seen_seqs:
                seen_seqs.add(amp_seq)
                deduped.append({
                    'primer_id'    : row['primer_id'],
                    'gene_id'      : row['gene_id'],
                    'amplicon_seq' : amp_seq,
                    'amplicon_size': row['amplicon_size']
                })

    with open(STAGE3_CSV, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['primer_id', 'gene_id', 'amplicon_seq', 'amplicon_size'])
        writer.writeheader()
        writer.writerows(deduped)

    chk['stage3_complete'] = True
    save_checkpoint(chk)

    update_stage_status("STAGE3", f"COMPLETE — raw={total_raw} deduped={len(deduped)}")
    log.info(f"STAGE 3 COMPLETE — Raw: {total_raw} | Deduped: {len(deduped)}")
    return len(deduped)

# ── STAGE 4 ──────────────────────────────────────────────────────────────────

def process_amplicon_stage4(row):
    pid     = row['primer_id']
    amp_seq = row['amplicon_seq']
    hits       = blast_sequence(pid, amp_seq, SPP_DB)
    max_pident = max((h[0] for h in hits), default=0.0)
    max_qcov   = max((h[1] for h in hits), default=0.0)
    discard    = any(h[0] >= 60.0 and h[1] >= 60.0 for h in hits)
    return row, max_pident, max_qcov, discard

def run_stage4(chk):
    update_stage_status("STAGE4", "STARTED")
    log.info("STAGE 4 START — Amplicon BLAST vs SPP DB")

    all_amplicons = []
    with open(STAGE3_CSV, newline='') as f:
        all_amplicons = list(csv.DictReader(f))

    total     = len(all_amplicons)
    processed = set(chk['stage4_processed'])

    log.info(f"Total amplicons: {total} | Already processed: {len(processed)}")

    out_fh  = open(STAGE4_CSV, 'a' if processed else 'w', newline='')
    writer  = csv.DictWriter(out_fh, fieldnames=['primer_id', 'gene_id', 'amplicon_seq', 'amplicon_size'])
    if not processed:
        writer.writeheader()

    survived   = 0
    eliminated = 0
    done_count = len(processed)
    batch      = []

    pending = [r for r in all_amplicons if r['primer_id'] not in processed]

    with ThreadPoolExecutor(max_workers=PARALLEL_JOBS) as executor:
        futures = {executor.submit(process_amplicon_stage4, r): r for r in pending}
        for future in as_completed(futures):
            row, max_pident, max_qcov, discard = future.result()
            pid = row['primer_id']

            with write_lock:
                if not discard:
                    writer.writerow(row)
                    out_fh.flush()
                    survived += 1
                else:
                    eliminated += 1

                batch.append(pid)
                done_count += 1

                if len(batch) >= BATCH_SIZE:
                    chk['stage4_processed'].extend(batch)
                    save_checkpoint(chk)
                    batch = []
                    update_progress("STAGE4", done_count, total, survived, eliminated)
                    log.info(f"STAGE4 progress: {done_count}/{total} | survived={survived} | eliminated={eliminated}")

    if batch:
        chk['stage4_processed'].extend(batch)
        save_checkpoint(chk)

    out_fh.close()
    chk['stage4_complete'] = True
    save_checkpoint(chk)

    update_progress("STAGE4", total, total, survived, eliminated)
    update_stage_status("STAGE4", f"COMPLETE — survived={survived} eliminated={eliminated}")
    log.info(f"STAGE 4 COMPLETE — Survived: {survived} | Eliminated: {eliminated}")
    return survived

# ── STAGE 5 ──────────────────────────────────────────────────────────────────

def process_amplicon_stage5(row):
    pid        = row['primer_id']
    amp_seq    = row['amplicon_seq']
    db_stages  = [('BSI_DB', BSI_DB)] + [(os.path.basename(db), db) for db in OTHER_SPP_DBS]
    discard    = False
    elim_stage = ''
    max_length = 0

    for stage_name, db_path in db_stages:
        hits = blast_sequence(pid, amp_seq, db_path)
        stage_max = max((h[2] for h in hits), default=0)
        if stage_max > max_length:
            max_length = stage_max
        if any(h[2] > 30 for h in hits):
            discard    = True
            elim_stage = stage_name
            break

    return row, max_length, discard, elim_stage

def run_stage5(chk):
    update_stage_status("STAGE5", "STARTED")
    log.info("STAGE 5 START — Amplicon BLAST vs BSI + Other SPP DBs")

    all_amplicons = []
    with open(STAGE4_CSV, newline='') as f:
        all_amplicons = list(csv.DictReader(f))

    total     = len(all_amplicons)
    processed = set(chk['stage5_processed'])

    log.info(f"Total amplicons: {total} | Already processed: {len(processed)}")

    out_fh  = open(STAGE5_CSV, 'a' if processed else 'w', newline='')
    writer  = csv.DictWriter(out_fh, fieldnames=['primer_id', 'gene_id', 'amplicon_seq', 'amplicon_size'])
    if not processed:
        writer.writeheader()

    survived   = 0
    eliminated = 0
    done_count = len(processed)
    batch      = []

    pending = [r for r in all_amplicons if r['primer_id'] not in processed]

    with ThreadPoolExecutor(max_workers=PARALLEL_JOBS) as executor:
        futures = {executor.submit(process_amplicon_stage5, r): r for r in pending}
        for future in as_completed(futures):
            row, max_length, discard, elim_stage = future.result()
            pid = row['primer_id']

            with write_lock:
                if not discard:
                    writer.writerow(row)
                    out_fh.flush()
                    survived += 1
                else:
                    eliminated += 1

                batch.append(pid)
                done_count += 1

                if len(batch) >= BATCH_SIZE:
                    chk['stage5_processed'].extend(batch)
                    save_checkpoint(chk)
                    batch = []
                    update_progress("STAGE5", done_count, total, survived, eliminated)
                    log.info(f"STAGE5 progress: {done_count}/{total} | survived={survived} | eliminated={eliminated}")

    if batch:
        chk['stage5_processed'].extend(batch)
        save_checkpoint(chk)

    out_fh.close()
    chk['stage5_complete'] = True
    save_checkpoint(chk)

    update_progress("STAGE5", total, total, survived, eliminated)
    update_stage_status("STAGE5", f"COMPLETE — survived={survived} eliminated={eliminated}")
    log.info(f"STAGE 5 COMPLETE — Survived: {survived} | Eliminated: {eliminated}")
    return survived

# ── MAIN ─────────────────────────────────────────────────────────────────────

def main():
    log.info(f"PIPELINE START — {PATHOGEN} — {timestamp}")
    update_stage_status("PIPELINE", f"STARTED — {PATHOGEN}")

    chk = load_checkpoint()

    if not chk['stage1_complete']:
        run_stage1(chk)
    else:
        log.info("Stage 1 already complete — skipping")

    if not chk['stage2_complete']:
        run_stage2(chk)
    else:
        log.info("Stage 2 already complete — skipping")

    if not chk['stage3_complete']:
        run_stage3(chk)
    else:
        log.info("Stage 3 already complete — skipping")

    if not chk['stage4_complete']:
        run_stage4(chk)
    else:
        log.info("Stage 4 already complete — skipping")

    if not chk['stage5_complete']:
        run_stage5(chk)
    else:
        log.info("Stage 5 already complete — skipping")

    update_stage_status("PIPELINE", "COMPLETE")
    log.info(f"PIPELINE COMPLETE — Final output: {STAGE5_CSV}")

if __name__ == '__main__':
    main()
