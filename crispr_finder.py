#!/usr/bin/env python3
#FOR USE IN POWERSHELL OR COMMAND PROMPT (NOT IDLE)
import csv
import argparse
from typing import Dict, List, Tuple

# =========================
# Helpers
# =========================
ALPHABET = ("A", "C", "G", "T")

def reverse_complement(seq: str) -> str:
    seq = seq.upper()
    return seq.translate(str.maketrans('ATCGN', 'TAGCN'))[::-1]

def gc_content(seq: str) -> float:
    s = seq.upper()
    if not s:
        return 0.0
    return (s.count('G') + s.count('C')) / len(s) * 100.0

def passes_gc(gc_percent: float, min_gc: float, max_gc: float) -> bool:
    return min_gc <= gc_percent <= max_gc

def has_homopolymer(seq: str, run: int) -> bool:
    """Return True if seq contains any base repeated >= run times consecutively."""
    if run <= 1:
        return True
    streak = 1
    for i in range(1, len(seq)):
        streak = streak + 1 if seq[i] == seq[i-1] else 1
        if streak >= run:
            return True
    return False

def read_fasta(path: str) -> str:
    with open(path, "r") as f:
        lines = f.readlines()
    seq = ''.join(line.strip() for line in lines if not line.startswith('>'))
    return seq.upper()

def build_kmer_index(sequence: str, k: int = 20) -> Dict[str, List[Tuple[str, int]]]:
    """Index all k-mers from both strands. Key is always 5'->3' in 'guide orientation'."""
    seq = sequence.upper()
    n = len(seq)
    index: Dict[str, List[Tuple[str, int]]] = {}
    # + strand kmers
    for i in range(n - k + 1):
        kmer = seq[i:i+k]
        index.setdefault(kmer, []).append(("+", i))
    # - strand kmers (store reverse-complement as key)
    for i in range(n - k + 1):
        kmer_plus = seq[i:i+k]
        kmer_minus = reverse_complement(kmer_plus)
        index.setdefault(kmer_minus, []).append(("-", i))
    return index

# ---- Hamming neighbors (mm1 / mm2) ----
def hamming_neighbors_1(seq: str) -> List[str]:
    out: List[str] = []
    s = list(seq)
    for i, ch in enumerate(s):
        for b in ALPHABET:
            if b != ch:
                tmp = s.copy()
                tmp[i] = b
                out.append(''.join(tmp))
    return out  # ~ len(seq)*3 = 60 for 20-mers

def hamming_neighbors_2(seq: str) -> List[str]:
    out: List[str] = []
    s = list(seq)
    n = len(s)
    for i in range(n - 1):
        ch_i = s[i]
        for j in range(i + 1, n):
            ch_j = s[j]
            for b_i in ALPHABET:
                if b_i == ch_i: continue
                for b_j in ALPHABET:
                    if b_j == ch_j: continue
                    tmp = s.copy()
                    tmp[i] = b_i
                    tmp[j] = b_j
                    out.append(''.join(tmp))
    return out  # ~ C(20,2)*9 = 1710

def count_exact(index: Dict[str, List[Tuple[str,int]]], kmer: str) -> int:
    return len(index.get(kmer, []))

def count_neighbors(index: Dict[str, List[Tuple[str,int]]], neighbors: List[str]) -> int:
    total = 0
    # small optimization: avoid double-counting when neighbors contain duplicates
    seen = set()
    for nb in neighbors:
        if nb in seen: 
            continue
        seen.add(nb)
        total += len(index.get(nb, []))
    return total

# =========================
# Core finder
# =========================
def find_crispr_targets(
    sequence: str,
    context: int,
    min_gc: float,
    max_gc: float,
    max_homopolymer: int,
    ban_tttt: bool,
    u6_mode: str,                # "prepend" or "reject"
    include_mm1: bool,
    include_mm2: bool,
    kmer_index: Dict[str, List[Tuple[str,int]]] | None = None
):
    """
    Return list of dict rows: Strand, Position, gRNA, PAM, GC_Content, Context,
                              U6_Adjusted, OffTarget_Exact, OffTarget_mm1, OffTarget_mm2
    """
    seq = sequence.upper()
    n = len(seq)
    if kmer_index is None:
        kmer_index = build_kmer_index(seq, k=20)

    rows = []

    # ---------- Forward strand: 20mer + NGG ----------
    for i in range(n - 22):
        window = seq[i:i+23]
        pam = window[-3:]  # 21..23
        if pam[1:] == "GG" and pam[0] in "ATCG":
            o_grna = window[:20]  # original 20mer
            gc = round(gc_content(o_grna), 2)

            # Filters on the 20mer
            if not passes_gc(gc, min_gc, max_gc):
                continue
            if has_homopolymer(o_grna, run=max_homopolymer+1):
                continue
            if ban_tttt and "TTTT" in o_grna:
                continue

            # U6 handling (output only)
            grna = o_grna
            u6_adjusted = False
            if not grna.startswith("G"):
                if u6_mode == "prepend":
                    grna = "G" + grna
                    u6_adjusted = True
                elif u6_mode == "reject":
                    continue

            # Context (report in + orientation)
            c_start = max(0, i - context)
            c_end = min(n, i + 20 + context)
            context_seq = seq[c_start:c_end]

            # Off-target scoring on original 20mer
            off_exact = max(0, count_exact(kmer_index, o_grna) - 1)
            mm1 = count_neighbors(kmer_index, hamming_neighbors_1(o_grna)) if include_mm1 else 0
            mm2 = count_neighbors(kmer_index, hamming_neighbors_2(o_grna)) if include_mm2 else 0

            rows.append({
                "Strand": "+",
                "Position": i,
                "gRNA": grna,
                "PAM": pam,
                "GC_Content": gc,
                "Context": context_seq,
                "U6_Adjusted": u6_adjusted,
                "OffTarget_Exact": off_exact,
                "OffTarget_mm1": mm1,
                "OffTarget_mm2": mm2
            })

    # ---------- Reverse strand: CCN + 20mer ----------
    for i in range(n - 22):
        pam = seq[i:i+3]  # 1..3 on + strand
        if pam[:2] == "CC" and pam[2] in "ATCG":
            twenty_on_plus = seq[i+3:i+23]  # 4..23 on + strand
            o_grna = reverse_complement(twenty_on_plus)  # 20mer in guide orientation
            gc = round(gc_content(o_grna), 2)

            # Filters on the 20mer
            if not passes_gc(gc, min_gc, max_gc):
                continue
            if has_homopolymer(o_grna, run=max_homopolymer+1):
                continue
            if ban_tttt and "TTTT" in o_grna:
                continue

            # U6 handling (output only)
            grna = o_grna
            u6_adjusted = False
            if not grna.startswith("G"):
                if u6_mode == "prepend":
                    grna = "G" + grna
                    u6_adjusted = True
                elif u6_mode == "reject":
                    continue

            # Context: capture around genomic segment, then present in guide orientation
            c_start = max(0, i - context)
            c_end = min(n, i + 23 + context)
            context_genome = seq[c_start:c_end]
            context_seq = reverse_complement(context_genome)

            # Off-target scoring on original 20mer
            off_exact = max(0, count_exact(kmer_index, o_grna) - 1)
            mm1 = count_neighbors(kmer_index, hamming_neighbors_1(o_grna)) if include_mm1 else 0
            mm2 = count_neighbors(kmer_index, hamming_neighbors_2(o_grna)) if include_mm2 else 0

            rows.append({
                "Strand": "-",
                "Position": i,
                "gRNA": grna,
                "PAM": pam,
                "GC_Content": gc,
                "Context": context_seq,
                "U6_Adjusted": u6_adjusted,
                "OffTarget_Exact": off_exact,
                "OffTarget_mm1": mm1,
                "OffTarget_mm2": mm2
            })

    return rows

# =========================
# CLI
# =========================
def parse_args():
    p = argparse.ArgumentParser(
        description="CRISPR-Cas9 gRNA finder with filters and off-target scoring (exact/mm1/mm2)."
    )
    p.add_argument("-i", "--input", required=True, help="Input FASTA path")
    p.add_argument("-o", "--output", default="crispr_finder_results.csv", help="Output CSV path")
    p.add_argument("--context", type=int, default=10, help="Flanking bases to include around gRNA (default: 10)")
    p.add_argument("--min-gc", type=float, default=40.0, help="Minimum GC%% (default: 40.0)")
    p.add_argument("--max-gc", type=float, default=60.0, help="Maximum GC%% (default: 60.0)")
    p.add_argument("--max-homopolymer", type=int, default=3, help="Reject if any run >= (max_homopolymer+1) (default: 3)")
    p.add_argument("--ban-tttt", action="store_true", help="Reject guides containing 'TTTT'")
    p.add_argument("--u6-mode", choices=["prepend", "reject"], default="prepend",
                   help="Handle 5'G for U6: prepend (default) or reject")
    p.add_argument("--no-mm1", action="store_true", help="Skip 1-mismatch counting (speed)")
    p.add_argument("--no-mm2", action="store_true", help="Skip 2-mismatch counting (speed)")
    return p.parse_args()

def main():
    args = parse_args()
    seq = read_fasta(args.input)
    kmer_index = build_kmer_index(seq, k=20)

    rows = find_crispr_targets(
        sequence=seq,
        context=args.context,
        min_gc=args.min_gc,
        max_gc=args.max_gc,
        max_homopolymer=args.max_homopolymer,
        ban_tttt=args.ban_tttt,
        u6_mode=args.u6_mode,
        include_mm1=not args.no_mm1,
        include_mm2=not args.no_mm2,
        kmer_index=kmer_index
    )

    # Write CSV
    fieldnames = ["Strand","Position","gRNA","PAM","GC_Content","Context",
                  "U6_Adjusted","OffTarget_Exact","OffTarget_mm1","OffTarget_mm2"]
    with open(args.output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    # Quick summary
    pre_ngg = sum(1 for i in range(len(seq)-22) if seq[i+20:i+23].endswith("GG"))
    pre_ccn = sum(1 for i in range(len(seq)-22) if seq[i:i+2] == "CC" and seq[i+2] in "ATCG")
    print(f"[Summary] Pre-filter: NGG={pre_ngg}, CCN={pre_ccn} | Kept={len(rows)}")
    print(f"[Done] Wrote {len(rows)} rows to {args.output}")

if __name__ == "__main__":
    main()
    
