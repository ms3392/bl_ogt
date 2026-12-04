#!/usr/bin/env python3
"""
Batch-annotate genomes with Bakta, with resume, retry, and QC.

For each genome in --genomes-dir:
  1. If a complete GFF3 already exists -> skip Bakta (but still re-evaluate QC).
  2. Otherwise run Bakta (wiping any partial output first), retrying on failure.
  3. Count genes in the GFF3 and flag the assembly as "bad" if too few.
  4. Record genome_id, n_genes, bad flag, runtime, etc. in a tracking TSV.

Safe to Ctrl-C and re-run: the tracking TSV is rewritten atomically after every
genome, and partial output for an interrupted genome is deleted and redone.

Example:
  python run_bakta.py --db /path/to/bakta_db --threads 8
"""
import argparse
import csv
import datetime
import os
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

FIELDS = [
    "genome_id", "status", "n_genes", "genome_size_bp", "genes_per_mb",
    "bad_assembly", "attempts", "runtime_sec", "last_updated", "note",
]

# Feature types counted as "genes" (gene features are excluded to avoid
# double-counting with CDS/RNA features).
GENE_TYPES = {"CDS", "tRNA", "tmRNA", "rRNA", "ncRNA", "ncRNA-region"}
FASTA_EXTS = (".fna", ".fa", ".fasta", ".fna.txt")


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def genome_id_from_path(p: Path) -> str:
    name = p.name
    for ext in FASTA_EXTS:
        if name.endswith(ext):
            return name[: -len(ext)]
    return p.stem


def fasta_length(path: Path) -> int:
    total = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def parse_gff(path: Path):
    """Return (n_genes, is_complete). A finished Bakta GFF3 has a ##FASTA
    section at the end; a file cut off mid-write won't."""
    n_genes = 0
    has_fasta = False
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    has_fasta = True
                    break
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 3 and cols[2] in GENE_TYPES:
                    n_genes += 1
    except OSError:
        return 0, False
    return n_genes, has_fasta


def gff_path(out_root: Path, gid: str) -> Path:
    # Bakta writes <prefix>.gff3
    return out_root / gid / f"{gid}.gff3"


def gff_is_complete(out_root: Path, gid: str) -> bool:
    p = gff_path(out_root, gid)
    if not p.exists() or p.stat().st_size == 0:
        return False
    return parse_gff(p)[1]


def load_table(path: Path) -> dict:
    if not path.exists():
        return {}
    with open(path, newline="") as fh:
        return {r["genome_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def save_table(path: Path, table: dict):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        for gid in sorted(table):
            w.writerow({k: table[gid].get(k, "") for k in FIELDS})
    os.replace(tmp, path)  # atomic


def container_prefix(args, genome: Path) -> list:
    """Command prefix for running Bakta inside a Singularity/Apptainer image.
    Returns [] when no image is given (Bakta is then called directly)."""
    if not args.sif:
        return []
    # Everything Bakta must read or write has to be bound into the container.
    binds = {
        str(Path.cwd()),
        str(args.db.resolve()),
        str(args.genomes_dir.resolve()),
        str(args.out_dir.resolve()),
        str(genome.resolve().parent),  # in case the genome is a symlink elsewhere
        *[str(Path(b).resolve()) for b in args.bind],
    }
    return [
        args.container_runtime, "exec",
        "--bind", ",".join(sorted(binds)),
        "--pwd", str(Path.cwd()),
        str(args.sif),
    ]


def run_bakta(genome: Path, out_root: Path, gid: str, args) -> int:
    outdir = out_root / gid
    if outdir.exists():
        shutil.rmtree(outdir)  # clear partial output from a previous attempt
    log_dir = out_root / "_logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        *container_prefix(args, genome),
        "bakta",
        "--db", str(args.db.resolve()),
        "--output", str(outdir.resolve()),
        "--prefix", gid,
        "--threads", str(args.threads),
        *shlex.split(args.bakta_args),
        str(genome.resolve()),
    ]
    with open(log_dir / f"{gid}.log", "a") as log:
        log.write(f"\n=== {datetime.datetime.now().isoformat()} :: {' '.join(cmd)}\n")
        log.flush()
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    return proc.returncode


def evaluate(n_genes: int, genome_size: int, args):
    """Return (bad, reason)."""
    gpm = n_genes / (genome_size / 1e6) if genome_size else 0.0
    reasons = []
    if n_genes < args.min_genes:
        reasons.append(f"n_genes {n_genes} < {args.min_genes}")
    if gpm < args.min_genes_per_mb:
        reasons.append(f"{gpm:.0f} genes/Mb < {args.min_genes_per_mb}")
    return bool(reasons), "; ".join(reasons), gpm


# ----------------------------------------------------------------------------
# Per-genome processing
# ----------------------------------------------------------------------------
def process_genome(genome: Path, out_root: Path, table: dict, args):
    gid = genome_id_from_path(genome)
    prev = table.get(gid, {})
    now = datetime.datetime.now().isoformat(timespec="seconds")
    genome_size = fasta_length(genome)

    attempts = 0
    runtime = 0.0
    note = ""

    if gff_is_complete(out_root, gid):
        # Resume: don't rerun Bakta; keep earlier runtime/attempt info if known.
        runtime = float(prev.get("runtime_sec") or 0) if prev.get("runtime_sec") else None
        attempts = prev.get("attempts", "")
        note = "skipped (existing complete gff3)"
        print(f"[skip]  {gid}")
    else:
        t0 = time.time()
        ok = False
        for attempts in range(1, args.max_retries + 1):
            print(f"[run]   {gid} (attempt {attempts}/{args.max_retries})")
            rc = run_bakta(genome, out_root, gid, args)
            if rc == 0 and gff_is_complete(out_root, gid):
                ok = True
                break
            why = f"exit code {rc}" if rc != 0 else "exit 0 but no complete gff3"
            print(f"[warn]  {gid}: {why}")
            note = f"last failure: {why}"
        runtime = round(time.time() - t0, 1)

        if not ok:
            table[gid] = {
                "genome_id": gid, "status": "failed", "n_genes": "",
                "genome_size_bp": genome_size, "genes_per_mb": "",
                "bad_assembly": "NA", "attempts": attempts,
                "runtime_sec": runtime, "last_updated": now,
                "note": f"Bakta failed after {attempts} attempts; {note}; see _logs/{gid}.log",
            }
            return

        note = ""

    n_genes, _ = parse_gff(gff_path(out_root, gid))
    bad, reason, gpm = evaluate(n_genes, genome_size, args)
    if bad:
        print(f"[BAD]   {gid}: {reason}")
    else:
        print(f"[ok]    {gid}: {n_genes} genes")

    table[gid] = {
        "genome_id": gid,
        "status": "bad_assembly" if bad else "ok",
        "n_genes": n_genes,
        "genome_size_bp": genome_size,
        "genes_per_mb": f"{gpm:.1f}",
        "bad_assembly": "TRUE" if bad else "FALSE",
        "attempts": attempts,
        "runtime_sec": "" if runtime is None else runtime,
        "last_updated": now,
        "note": "; ".join(x for x in (note, reason) if x),
    }
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genomes-dir", type=Path, default=Path("./genomes"))
    ap.add_argument("--out-dir", type=Path, default=Path("./bakta_out"))
    ap.add_argument("--db", type=Path, required=True, help="Bakta database path")
    ap.add_argument("--summary", type=Path, default=Path("bakta_summary.tsv"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--max-retries", type=int, default=3)
    ap.add_argument("--min-genes", type=int, default=100,
                    help="Flag assembly as bad below this many genes")
    ap.add_argument("--min-genes-per-mb", type=float, default=300,
                    help="Flag assembly as bad below this gene density")
    ap.add_argument("--sif", type=Path, default=None,
                    help="Path to a Bakta Singularity image, e.g. "
                         "/programs/bakta-1.12.2/bakta.sif. If omitted, 'bakta' "
                         "is called directly from PATH.")
    ap.add_argument("--container-runtime", default="singularity",
                    help="Container executable (singularity or apptainer)")
    ap.add_argument("--bind", action="append", default=[],
                    help="Extra directory to bind into the container (repeatable). "
                         "CWD, db, genomes and output dirs are bound automatically.")
    ap.add_argument("--bakta-args", default="",
                    help='Extra Bakta flags, quoted, e.g. "--skip-plot --complete"')
    args = ap.parse_args()

    if args.sif:
        if not args.sif.is_file():
            sys.exit(f"ERROR: Singularity image not found: {args.sif}")
        if shutil.which(args.container_runtime) is None:
            sys.exit(f"ERROR: '{args.container_runtime}' not found on PATH "
                     "(try --container-runtime apptainer, or load the module)")
    elif shutil.which("bakta") is None:
        sys.exit("ERROR: 'bakta' not found on PATH. Use --sif to run it from a "
                 "Singularity image, or set PATH/PYTHONPATH before running.")

    genomes = sorted(p for p in args.genomes_dir.iterdir()
                     if p.is_file() and p.name.endswith(FASTA_EXTS))
    if not genomes:
        sys.exit(f"No FASTA files ({', '.join(FASTA_EXTS)}) found in {args.genomes_dir}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    table = load_table(args.summary)
    print(f"Found {len(genomes)} genomes; {len(table)} already in {args.summary}")

    current = None
    try:
        for g in genomes:
            current = genome_id_from_path(g)
            process_genome(g, args.out_dir, table, args)
            save_table(args.summary, table)  # checkpoint after every genome
    except KeyboardInterrupt:
        print("\nInterrupted.")
        if current and not gff_is_complete(args.out_dir, current):
            shutil.rmtree(args.out_dir / current, ignore_errors=True)
            print(f"Removed partial output for {current}; it will be redone on restart.")
        save_table(args.summary, table)
        sys.exit(130)

    n_bad = sum(r["status"] == "bad_assembly" for r in table.values())
    n_fail = sum(r["status"] == "failed" for r in table.values())
    print(f"\nDone. {len(table)} genomes tracked | {n_bad} bad assemblies | {n_fail} failed")
    print(f"Summary: {args.summary}")

if __name__ == "__main__":
    main()
