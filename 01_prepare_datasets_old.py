#!/usr/bin/env python3
"""
Step 1: Prepare motif-perturbed and matched-random datasets.

For each TF in your FIMO results, generates:
  - mutated_{TF}.fa  : motif sites perturbed by chosen strategy
  - random_{TF}.fa   : matched random regions perturbed identically (control)

Perturbation strategies:
  shuffle   — shuffle nucleotides within the region (original behaviour)
  snp_N     — introduce exactly N random SNPs in the region
  snp_scan  — one file per SNP count 1..MAX_SNPS (for dosage analysis)
"""

import argparse
import os
import re
import random
import logging
from collections import defaultdict
from Bio import SeqIO

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

NUCLEOTIDES = list("ACGT")


# ─── Mutation strategies ────────────────────────────────────────────────────

def mutate_shuffle(seq_list, start, end, **_):
    """Shuffle nucleotides within [start, end)."""
    region = seq_list[start:end]
    random.shuffle(region)
    seq_list[start:end] = region
    return seq_list


def mutate_snp(seq_list, start, end, n_snps=1, **_):
    """
    Introduce exactly n_snps point mutations within [start, end).
    Each changed position is guaranteed to differ from the original.
    """
    length = end - start
    if length == 0:
        return seq_list
    n = min(n_snps, length)
    positions = random.sample(range(start, end), n)
    for pos in positions:
        orig = seq_list[pos]
        alts = [b for b in NUCLEOTIDES if b != orig]
        seq_list[pos] = random.choice(alts)
    return seq_list


STRATEGIES = {
    "shuffle": mutate_shuffle,
    "snp": mutate_snp,
}


# ─── FIMO helpers ────────────────────────────────────────────────────────────

def parse_fimo(fimo_file, motif_to_tfs):
    """
    Returns:
        tf_name_hits : {tf_name: [(seq_id, start0, end0), ...]}
        tf_to_sequences : {tf_name: set(seq_ids)}
    """
    tf_name_hits = defaultdict(list)
    with open(fimo_file) as fh:
        header = fh.readline()
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.strip().split("\t")
            if len(cols) < 6:
                continue
            motif_id = cols[0]
            seq_id   = cols[2]
            start    = int(cols[3]) - 1   # 0-based
            end      = int(cols[4])       # exclusive

            for tf in motif_to_tfs.get(motif_id, []):
                tf_name_hits[tf].append((seq_id, start, end))

    tf_to_sequences = {
        tf: set(s for s, _, _ in hits)
        for tf, hits in tf_name_hits.items()
    }
    return tf_name_hits, tf_to_sequences


def parse_motif_mapping(meme_files, target_tfs):
    """Build motif_id -> [tf_name] from one or more .meme files."""
    motif_to_tfs = defaultdict(list)
    for path in meme_files:
        with open(path) as fh:
            for line in fh:
                if not line.startswith("MOTIF"):
                    continue
                parts = line.strip().split()
                motif_id = parts[1]
                full_name = parts[2].split(".")[-1].upper()
                name_components = re.split(r"::|[\(\)]", full_name)
                for comp in name_components:
                    if comp in target_tfs:
                        motif_to_tfs[motif_id].append(comp)
    return motif_to_tfs


# ─── Core dataset generator ──────────────────────────────────────────────────

def generate_datasets(
    sequences,
    tf_name_hits,
    output_dir,
    strategy,
    n_snps=1,
    seed=42,
    prefix_mutated="mutated",
    prefix_random="random",
    resume=False,
):
    """
    For each TF write two FASTA files:
      {prefix_mutated}_{TF}.fa  — motif sites perturbed
      {prefix_random}_{TF}.fa   — matched random regions perturbed (same size, count)
    """
    random.seed(seed)
    os.makedirs(output_dir, exist_ok=True)

    mutate_fn = STRATEGIES[strategy]
    strategy_kwargs = {"n_snps": n_snps}

    for tf, hits in tf_name_hits.items():
        log.info(f"  TF: {tf}  ({len(hits)} FIMO hits)")

        # group hits by sequence
        seq_to_hits = defaultdict(list)
        for seq_id, start, end in hits:
            seq_to_hits[seq_id].append((start, end))

        seq_len_example = len(next(iter(sequences.values())))

        mut_path  = os.path.join(output_dir, f"{prefix_mutated}_{tf}.fa")
        rand_path = os.path.join(output_dir, f"{prefix_random}_{tf}.fa")

        if resume and os.path.exists(mut_path) and os.path.exists(rand_path):
            log.info(f"  [skip] {tf} — FASTAs already exist")
            continue

        with open(mut_path, "w") as fmut, open(rand_path, "w") as frand:
            for seq_id, seq in sequences.items():
                seq_len = len(seq)
                regions = seq_to_hits.get(seq_id, [])

                # ── mutated: perturb actual motif sites ──
                seq_list = list(seq)
                for (s, e) in regions:
                    seq_list = mutate_fn(seq_list, s, e, **strategy_kwargs)
                fmut.write(f">{seq_id}\n{''.join(seq_list)}\n")

                # ── random control: perturb same-size random regions ──
                # Rules:
                #   1. Exactly one random window per motif hit (same length)
                #   2. Window must not overlap any motif site in this sequence
                #   3. Windows must not overlap each other
                seq_list_r = list(seq)
                forbidden = set()
                for (s, e) in regions:
                    for i in range(s, e):
                        forbidden.add(i)

                used = set()  # positions already claimed by earlier random windows
                for (s, e) in regions:
                    length = e - s
                    if seq_len < length:
                        continue
                    # Collect candidate start positions whose window avoids
                    # both motif sites and previously placed random windows
                    blocked = forbidden | used
                    candidates = [
                        i for i in range(seq_len - length + 1)
                        if not any((i + k) in blocked for k in range(length))
                    ]
                    if not candidates:
                        # No valid non-overlapping position — skip this window
                        # so we don't inflate the random perturbation count
                        continue
                    rand_start = random.choice(candidates)
                    rand_end   = rand_start + length
                    seq_list_r = mutate_fn(seq_list_r, rand_start, rand_end, **strategy_kwargs)
                    for i in range(rand_start, rand_end):
                        used.add(i)
                frand.write(f">{seq_id}\n{''.join(seq_list_r)}\n")

        log.info(f"    → {mut_path}")
        log.info(f"    → {rand_path}")
        verify_modification_counts(sequences, mut_path, rand_path)

    log.info("Done generating datasets.")


def verify_modification_counts(sequences, mut_fasta, rand_fasta):
    """
    Sanity check: for every sequence, count positions that differ from
    the original and assert random never exceeds mutated.
    Prints a summary and returns False if any violation is found.
    """
    from Bio import SeqIO

    mut_seqs  = {r.id: str(r.seq) for r in SeqIO.parse(mut_fasta,  "fasta")}
    rand_seqs = {r.id: str(r.seq) for r in SeqIO.parse(rand_fasta, "fasta")}

    violations = 0
    for seq_id, orig in sequences.items():
        n_mut  = sum(a != b for a, b in zip(orig, mut_seqs.get(seq_id,  orig)))
        n_rand = sum(a != b for a, b in zip(orig, rand_seqs.get(seq_id, orig)))
        if n_rand > n_mut:
            log.warning(f"VIOLATION {seq_id}: mutated={n_mut} random={n_rand}")
            violations += 1

    if violations == 0:
        log.info(f"  OK — random never exceeds mutated ({len(sequences)} sequences checked)")
        return True
    else:
        log.error(f"  {violations} violations found!")
        return False


# ─── SNP dosage scan ─────────────────────────────────────────────────────────

def generate_snp_scan(
    sequences,
    tf_name_hits,
    base_output_dir,
    max_snps,
    seed=42,
    resume=False,
):
    """
    Generate one pair of datasets (mutated + random) per SNP count
    from 1 to max_snps, saved in subdirs snp_1/, snp_2/, ..., snp_N/
    """
    for n in range(1, max_snps + 1):
        out_dir = os.path.join(base_output_dir, f"snp_{n}")
        log.info(f"=== SNP count {n} → {out_dir} ===")
        generate_datasets(
            sequences=sequences,
            tf_name_hits=tf_name_hits,
            output_dir=out_dir,
            strategy="snp",
            n_snps=n,
            seed=seed,
            resume=resume,
        )


# ─── CLI ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Generate motif-perturbed FASTA datasets")
    parser.add_argument("--fasta",       required=True,  help="Input FASTA (augmented train+test)")
    parser.add_argument("--fimo",        required=True,  help="FIMO output .tsv")
    parser.add_argument("--meme",        required=True,  nargs="+", help="MEME motif file(s) (for TF name mapping)")
    parser.add_argument("--tf_list",     required=True,  nargs="+", help="Text file(s) with target TF names (one per line)")
    parser.add_argument("--output_dir",  required=True,  help="Output directory for FASTA datasets")
    parser.add_argument("--strategy",    default="shuffle",
                        choices=["shuffle", "snp", "snp_scan"],
                        help="Perturbation strategy")
    parser.add_argument("--n_snps",      type=int, default=1,
                        help="Number of SNPs per motif site (for strategy=snp)")
    parser.add_argument("--max_snps",    type=int, default=5,
                        help="Max SNPs for snp_scan mode")
    parser.add_argument("--seed",        type=int, default=42)
    parser.add_argument("--resume",      action="store_true",
                        help="Skip TFs whose output FASTAs already exist")
    args = parser.parse_args()

    # Load target TF names
    target_tfs = set()
    for path in args.tf_list:
        with open(path) as fh:
            target_tfs.update(l.strip().upper() for l in fh if l.strip())
    log.info(f"Loaded {len(target_tfs)} target TFs")

    # Build motif → TF name mapping
    motif_to_tfs = parse_motif_mapping(args.meme, target_tfs)
    log.info(f"Mapped {len(motif_to_tfs)} JASPAR motif IDs to TF names")

    # Load sequences
    log.info(f"Loading sequences from {args.fasta} ...")
    sequences = {rec.id: str(rec.seq) for rec in SeqIO.parse(args.fasta, "fasta")}
    log.info(f"Loaded {len(sequences)} sequences")

    # Parse FIMO
    log.info(f"Parsing FIMO hits from {args.fimo} ...")
    tf_name_hits, tf_to_seqs = parse_fimo(args.fimo, motif_to_tfs)
    log.info(f"Found hits for {len(tf_name_hits)} TFs")

    # Generate
    if args.strategy == "snp_scan":
        generate_snp_scan(
            sequences=sequences,
            tf_name_hits=tf_name_hits,
            base_output_dir=args.output_dir,
            max_snps=args.max_snps,
            seed=args.seed,
            resume=args.resume,
        )
    else:
        generate_datasets(
            sequences=sequences,
            tf_name_hits=tf_name_hits,
            output_dir=args.output_dir,
            strategy=args.strategy,
            n_snps=args.n_snps,
            seed=args.seed,
            resume=args.resume,
        )


if __name__ == "__main__":
    main()