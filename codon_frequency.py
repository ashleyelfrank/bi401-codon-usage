from pathlib import Path
from collections import Counter
import pickle

project_dir = Path(__file__).resolve().parent.parent
data_file = (
    project_dir / "data" / "ncbi_dataset" / "ncbi_dataset" / "data"
    / "GCA_000001215.4" / "cds_from_genomic.fna"
)
cache_file = project_dir / "data" / "counts_600nt.pkl"

amino_acids = {
    "A": ["GCT", "GCC", "GCA", "GCG"],
    "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
    "N": ["AAT", "AAC"],
    "D": ["GAT", "GAC"],
    "C": ["TGT", "TGC"],
    "Q": ["CAA", "CAG"],
    "E": ["GAA", "GAG"],
    "G": ["GGT", "GGC", "GGA", "GGG"],
    "H": ["CAT", "CAC"],
    "I": ["ATT", "ATC", "ATA"],
    "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
    "K": ["AAA", "AAG"],
    "M": ["ATG"],
    "F": ["TTT", "TTC"],
    "P": ["CCT", "CCC", "CCA", "CCG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"],
    "T": ["ACT", "ACC", "ACA", "ACG"],
    "W": ["TGG"],
    "Y": ["TAT", "TAC"],
    "V": ["GTT", "GTC", "GTA", "GTG"],
}
codon_to_aa = {c: aa for aa, cs in amino_acids.items() for c in cs}


def read_fasta(file_path):
    records, header, parts = [], None, []
    with file_path.open("r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts)))
                header, parts = line, []
            else:
                parts.append(line)
    if header is not None:
        records.append((header, "".join(parts)))
    return records


def count_first_600(records, bin_size=30):
    counts = {}
    for header, seq in records:
        seq = seq.upper()[:600]
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i + 3]
            if codon not in codon_to_aa:
                continue
            key = (codon_to_aa[codon], i // bin_size)
            counts.setdefault(key, Counter())[codon] += 1
    return counts


# Compute once, reuse the saved copy
if cache_file.exists():
    with cache_file.open("rb") as f:
        counts_600nt = pickle.load(f)
    print("Loaded cached counts")
else:
    counts_600nt = count_first_600(read_fasta(data_file))
    with cache_file.open("wb") as f:
        pickle.dump(counts_600nt, f)
    print("Computed and cached counts")

# ----  experiments go below this line ----
for b in range(20):
    c = counts_600nt[("S", b)]
    print(b, sum(c.values()), dict(c))
