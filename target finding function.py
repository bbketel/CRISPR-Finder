import csv

# --- Helpers ---
def reverse_complement(seq: str) -> str:
    """Return the reverse complement (5'->3') of a DNA sequence."""
    seq = seq.upper()
    complement = str.maketrans('ATCGN', 'TAGCN')
    return seq.translate(complement)[::-1]

def gc_content(seq: str) -> float:
    """GC% for a DNA sequence."""
    s = seq.upper()
    gc = s.count('G') + s.count('C')
    return (gc / len(s)) * 100 if s else 0.0

def passes_gc(gc_percent, min_gc=40.0, max_gc=60.0):
    return min_gc <= gc_percent <= max_gc

def has_homopolymer(seq, run=4):
    """Return True if seq contains any base repeated 'run' times in a row."""
    if run <= 1:
        return True
    streak = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i-1]:
            streak += 1
            if streak >= run:
                return True
        else:
            streak = 1
    return False

def build_kmer_index(sequence: str, k: int = 20):
    """Return dict: { gRNA_20mer (5'->3'): [(strand, pos), ...] }."""
    seq = sequence.upper()
    n = len(seq)
    index = {}

    # + strand kmers
    for i in range(n - k + 1):
        kmer = seq[i:i+k]
        index.setdefault(kmer, []).append(("+", i))

    # - strand kmers (store reverse-complement as the key)
    for i in range(n - k + 1):
        kmer_plus_slice = seq[i:i+k]
        kmer_minus = reverse_complement(kmer_plus_slice)
        index.setdefault(kmer_minus, []).append(("-", i))

    return index

ALPHABET = ("A","C","G","T")

def hamming_neighbors_1(seq: str):
    """All sequences exactly 1 mismatch from seq."""
    out = []
    s = list(seq)
    for i, ch in enumerate(s):
        for base in ALPHABET:
            if base != ch:
                tmp = s.copy()
                tmp[i] = base
                out.append("".join(tmp))
    return out  # size ~= len(seq) * 3 (=> 60 for 20-mers)

def hamming_neighbors_2(seq: str):
    """All sequences exactly 2 mismatches from seq (i<j)."""
    out = []
    s = list(seq)
    n = len(s)
    for i in range(n-1):
        ch_i = s[i]
        for j in range(i+1, n):
            ch_j = s[j]
            for b_i in ALPHABET:
                if b_i == ch_i: continue
                for b_j in ALPHABET:
                    if b_j == ch_j: continue
                    tmp = s.copy()
                    tmp[i] = b_i
                    tmp[j] = b_j
                    out.append("".join(tmp))
    return out  # size ~= C(20,2)*9 = 1710

def count_exact(index: dict, kmer: str) -> int:
    return len(index.get(kmer, []))

def count_neighbors(index: dict, neighbors: list[str]) -> int:
    total = 0
    for nb in neighbors:
        total += len(index.get(nb, []))
    return total


def read_fasta(filepath: str) -> str:
    """Read a (single-record) FASTA file to a contiguous upper-case DNA string."""
    with open(filepath, 'r') as f:
        lines = f.readlines()
    sequence = ''.join(line.strip() for line in lines if not line.startswith('>'))
    return sequence.upper()

# --- Core ---
def find_crispr_targets(sequence: str, context: int = 10,
                        min_gc: float = 40.0, max_gc: float = 60.0,
                        max_homopolymer: int = 3,
                        kmer_index: dict | None = None):
    if kmer_index is None:
        kmer_index = build_kmer_index(sequence, k=20)

    results = []
    seq = sequence.upper()
    n = len(seq)

    # Forward strand
    for i in range(n - 22):
        window = seq[i:i+23]
        pam = window[-3:]
        if pam[1:] == "GG" and pam[0] in "ATCG":
            o_grna = window[:20]
            gc = round(gc_content(o_grna), 2)

            # --- quality filters ---
            if not passes_gc(gc, min_gc, max_gc):
                continue
            if has_homopolymer(o_grna, run=max_homopolymer+1):
                continue
            # Reject if contains TTTT
            if "TTTT" in o_grna:
                continue

            # U6 promoter adjustment
            grna = o_grna
            u6_adjusted = False
            if not grna.startswith("G"):
                grna = "G" + grna
                u6_adjusted = True
            # -----------------------
            # Exact off-targets (exclude self)
            off_exact_total = count_exact(kmer_index, o_grna)
            off_exact = max(0, off_exact_total - 1)

            # Mismatch-tolerant off-targets (PAM-agnostic; both strands captured by index)
            mm1_total = count_neighbors(kmer_index, hamming_neighbors_1(o_grna))
            mm2_total = count_neighbors(kmer_index, hamming_neighbors_2(o_grna))

            # Exclude self if somehow counted (shouldn’t be in mm1/mm2, but safe)
            # (No subtraction needed in normal cases because neighbors != self.)

            c_start = max(0, i - context)
            c_end = min(n, i + 20 + context)
            context_seq = seq[c_start:c_end]
            # Off-target exact matches (PAM-agnostic; both strands)
            off_exact_total = len(kmer_index.get(o_grna, []))
            off_exact = max(0, off_exact_total - 1)
            results.append({
                "Strand": "+",
                "Position": i,
                "gRNA": grna,
                "PAM": pam,
                "GC_Content": gc,
                "Context": context_seq,
                "U6_Adjusted": u6_adjusted,
                "OffTarget_Exact": off_exact,
                "OffTarget_mm1": mm1_total,
                "OffTarget_mm2": mm2_total
            })


    # Reverse strand
    for i in range(n - 22):
        pam = seq[i:i+3]  # CCN
        if pam[:2] == "CC" and pam[2] in "ATCG":
            grna_genomic_slice = seq[i+3:i+23]
            o_grna = reverse_complement(grna_genomic_slice)
            gc = round(gc_content(o_grna), 2)

            # --- quality filters ---
            if not passes_gc(gc, min_gc, max_gc):
                continue
            if has_homopolymer(o_grna, run=max_homopolymer+1):
                continue
            # Reject if contains TTTT
            if "TTTT" in o_grna:
                continue

            # U6 promoter adjustment
            grna = o_grna
            u6_adjusted = False
            if not grna.startswith("G"):
                grna = "G" + grna
                u6_adjusted = True

            # -----------------------
            # Exact off-targets (exclude self)
            off_exact_total = count_exact(kmer_index, o_grna)
            off_exact = max(0, off_exact_total - 1)

            # Mismatch-tolerant off-targets (PAM-agnostic; both strands captured by index)
            mm1_total = count_neighbors(kmer_index, hamming_neighbors_1(o_grna))
            mm2_total = count_neighbors(kmer_index, hamming_neighbors_2(o_grna))

            # Exclude self if somehow counted (shouldn’t be in mm1/mm2, but safe)
            # (No subtraction needed in normal cases because neighbors != self.)

            c_start = max(0, i - context)
            c_end = min(n, i + 23 + context)
            context_genome = seq[c_start:c_end]
            context_in_grna_orientation = reverse_complement(context_genome)
            # Off-target exact matches (PAM-agnostic; both strands)
            off_exact_total = len(kmer_index.get(o_grna, []))
            off_exact = max(0, off_exact_total - 1)  # exclude the current site
            results.append({
                "Strand": "-",
                "Position": i,
                "gRNA": grna,
                "PAM": pam,
                "GC_Content": gc,
                "Context": context_in_grna_orientation,
                "U6_Adjusted": u6_adjusted,
                "OffTarget_Exact": off_exact,
                "OffTarget_mm1": mm1_total,
                "OffTarget_mm2": mm2_total
            })
    return results


# --- CLI entrypoint ---
if __name__ == "__main__":
    fasta_path = input("Enter the path to your FASTA file: ").strip().strip('"').strip("'")
    sequence = read_fasta(fasta_path)
    kmer_index = build_kmer_index(sequence, k=20)


    results = find_crispr_targets(sequence, context=10, min_gc=35, max_gc=70, max_homopolymer=4, kmer_index=kmer_index)
    pre_ngg = sum(1 for i in range(len(sequence)-22)
              if sequence[i+20:i+23].upper().endswith("GG"))
    pre_ccn = sum(1 for i in range(len(sequence)-22)
              if sequence[i:i+2].upper() == "CC" and sequence[i+2].upper() in "ATCG")
    #print(f"[Diag] Pre-filter candidates: NGG={pre_ngg}, CCN={pre_ccn}")
    #print(f"[Diag] Kept after filters: {len(results)}")


    out_csv = input("Enter output CSV filename (e.g., results.csv): ").strip().strip('"').strip("'")
    if not out_csv:
        out_csv = "crispr_results.csv"

    with open(out_csv, mode='w', newline='') as f:
        fieldnames = ["Strand","Position","gRNA","PAM","GC_Content","Context","U6_Adjusted","OffTarget_Exact","OffTarget_mm1","OffTarget_mm2"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"Found {len(results)} targets. Saved to {out_csv}")



