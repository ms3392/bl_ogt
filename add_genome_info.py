#!/usr/bin/env python3
"""
Add genome length, GC content and optimal growth temperature (OGT) columns to
bakta_summary.tsv.

  python add_genome_info.py bakta_summary.tsv ./genomes ogt.csv

- Genome length / GC come from the genome FASTA files (searched recursively
  in the genomes directory). Each genome is matched to a summary row by file
  name, using the same genome_id rule as run_bakta.py (name minus .fna/.fa/...).
- OGT comes from the OGT file, matched on accession. Matching tolerates extra
  text after the accession in the genome ID (e.g. GCF_000005825.2_ASM582v2_genomic)
  and a differing version suffix (GCF_000005825.1 vs .2).
- Safe to re-run: the three columns are overwritten, everything else is kept.

New columns: genome_length_bp, gc_percent, ogt
"""
import argparse
import csv
import os
import re
import sys
from pathlib import Path

FASTA_EXTS = (".fna", ".fa", ".fasta", ".fna.txt")
NEW_COLS = ["genome_length_bp", "gc_percent", "ogt"]


def genome_id_from_path(p: Path) -> str:
    for ext in FASTA_EXTS:
        if p.name.endswith(ext):
            return p.name[: -len(ext)]
    return p.stem


def fasta_stats(path: Path):
    """Return (length_bp, gc_percent). GC% = (G+C) / (A+C+G+T), so N's and other
    ambiguity codes count toward length but not toward the GC denominator."""
    total = gc = acgt = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            s = line.strip().upper()
            total += len(s)
            g = s.count("G") + s.count("C")
            gc += g
            acgt += g + s.count("A") + s.count("T")
    return total, (100.0 * gc / acgt if acgt else None)


def strip_version(acc: str) -> str:
    return re.sub(r"\.\d+$", "", acc)


def candidates(genome_id: str):
    """Possible accession strings contained at the start of a genome ID,
    longest first: the whole ID, then prefixes cut at '_', '.', '-'."""
    cuts = [i for i, ch in enumerate(genome_id) if ch in "_.-"]
    out = [genome_id] + [genome_id[:i] for i in reversed(cuts) if i > 0]
    return out


def load_ogt(path: Path, acc_col: int, ogt_col: int, delimiter):
    if delimiter is None:
        delimiter = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    ogt = {}
    n_rows = n_bad = n_conflict = 0
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter=delimiter))
    if not rows:
        sys.exit(f"ERROR: {path} is empty")

    # Skip a header row if the OGT field of the first row isn't a number.
    try:
        float(rows[0][ogt_col - 1])
    except (ValueError, IndexError):
        rows = rows[1:]

    for r in rows:
        if len(r) < max(acc_col, ogt_col):
            continue
        n_rows += 1
        acc = r[acc_col - 1].strip()
        try:
            val = float(r[ogt_col - 1])
        except ValueError:
            n_bad += 1
            continue
        for key in {acc, strip_version(acc)}:
            if key in ogt and ogt[key] != val:
                n_conflict += 1  # keep the first value seen
            else:
                ogt.setdefault(key, val)
    print(f"OGT file: {n_rows} rows, {len(ogt)} accession keys, "
          f"{n_bad} rows with non-numeric OGT, {n_conflict} conflicting duplicates "
          f"(first value kept)")
    return ogt


def lookup_ogt(genome_id: str, ogt: dict):
    for c in candidates(genome_id):
        for key in (c, strip_version(c)):
            if key in ogt:
                return ogt[key]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("summary", type=Path, help="bakta_summary.tsv")
    ap.add_argument("genomes_dir", type=Path)
    ap.add_argument("ogt_file", type=Path)
    ap.add_argument("--acc-col", type=int, default=4,
                    help="1-based column of the accession in the OGT file (default 4)")
    ap.add_argument("--ogt-col", type=int, default=5,
                    help="1-based column of the OGT in the OGT file (default 5)")
    ap.add_argument("--delimiter", default=None,
                    help="OGT file delimiter (default: tab for .tsv/.txt, else comma)")
    ap.add_argument("--output", type=Path, default=None,
                    help="Output file (default: overwrite the summary in place)")
    args = ap.parse_args()

    # --- read summary ---
    with open(args.summary, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames)
        rows = list(reader)
    fields += [c for c in NEW_COLS if c not in fields]

    # --- index genome files by genome_id ---
    files = {}
    for p in args.genomes_dir.rglob("*"):
        if p.is_file() and p.name.endswith(FASTA_EXTS):
            files.setdefault(genome_id_from_path(p), p)
    print(f"Found {len(files)} FASTA files in {args.genomes_dir}")

    ogt = load_ogt(args.ogt_file, args.acc_col, args.ogt_col, args.delimiter)

    # --- fill in columns ---
    no_fasta, no_ogt = [], []
    for i, row in enumerate(rows, 1):
        gid = row["genome_id"]
        row.update({c: "" for c in NEW_COLS})

        p = files.get(gid)
        if p is None:
            no_fasta.append(gid)
        else:
            length, gc = fasta_stats(p)
            row["genome_length_bp"] = length
            row["gc_percent"] = "" if gc is None else f"{gc:.2f}"

        val = lookup_ogt(gid, ogt)
        if val is None:
            no_ogt.append(gid)
        else:
            row["ogt"] = f"{val:g}"

        if i % 200 == 0:
            print(f"  processed {i}/{len(rows)}")

    # --- write atomically ---
    out = args.output or args.summary
    tmp = out.with_suffix(out.suffix + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, out)

    print(f"\nWrote {out} ({len(rows)} genomes)")
    print(f"  no FASTA found: {len(no_fasta)}   no OGT match: {len(no_ogt)}")
    for label, lst in (("No FASTA", no_fasta), ("No OGT", no_ogt)):
        if lst:
            shown = ", ".join(lst[:10]) + (" ..." if len(lst) > 10 else "")
            print(f"  {label}: {shown}")


if __name__ == "__main__":
    main()
