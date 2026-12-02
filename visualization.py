from pathlib import Path
from collections import Counter, defaultdict
import csv
import matplotlib.pyplot as plt
# ==========================================
# FILE PATHS
# ==========================================

project_dir = Path(__file__).resolve().parent.parent

data_file = (
    project_dir / "data"
    / "ncbi_dataset"
    / "ncbi_dataset"
    / "data"
    / "GCA_000001215.4"
    / "cds_from_genomic.fna"
)

output_dir = project_dir / "data"
output_dir.mkdir(exist_ok=True)

print("Data file exists:", data_file.exists())

# ==========================================
# AMINO ACID TO CODON MAPPING
# ==========================================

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
    "V": ["GTT", "GTC", "GTA", "GTG"]
}

print("Number of amino acids:", len(amino_acids))
print("Alanine codons:", amino_acids["A"])

# ==========================================
# READ FASTA RECORDS
# ==========================================

def read_fasta(file_path):
    records = []
    header = None
    sequence_parts = []

    with file_path.open("r") as fasta_file:
        for line in fasta_file:
            line = line.strip()

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_parts)))

                header = line
                sequence_parts = []

            else:
                sequence_parts.append(line)

    # Save the final record
    if header is not None:
        records.append((header, "".join(sequence_parts)))

    return records


records = read_fasta(data_file)

print("Total FASTA records:", len(records))
print("First sequence length:", len(records[0][1]))
print("First sequence:", records[0][1][:30])

# ==========================================
# CODON TO AMINO ACID LOOKUP
# ==========================================

codon_to_aa = {}

for amino_acid, codons in amino_acids.items():
    for codon in codons:
        codon_to_aa[codon] = amino_acid

print("Total sense codons:", len(codon_to_aa))
print("ATG codes for:", codon_to_aa["ATG"])
print("GCT codes for:", codon_to_aa["GCT"])

# ==========================================
# POSITIONAL CODON COUNTING
# ==========================================

def count_positional_codons(sequence, bin_size):
    positional_counts = {}

    # Process complete codons only, starting at the CDS reading frame
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3].upper()

        # Skip ambiguous or non-standard codons
        if codon not in codon_to_aa:
            continue

        amino_acid = codon_to_aa[codon]

        # Assign codon to a positional bin
        bin_number = i // bin_size

        key = (amino_acid, bin_number)

        if key not in positional_counts:
            positional_counts[key] = Counter()

        positional_counts[key][codon] += 1

    return positional_counts


# Test the function on the first CDS
test_counts = count_positional_codons(records[0][1], 30)

print("Number of amino acid/bin combinations:", len(test_counts))
print("First few results:", list(test_counts.items())[:5])

# ==========================================
# AGGREGATE ALL CDS RECORDS
# ==========================================

def aggregate_positional_codons(records, bin_size):
    genome_counts = {}

    for record_number, (header, sequence) in enumerate(records, start=1):

        sequence = sequence.upper()

        for i in range(0, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]

            if codon not in codon_to_aa:
                continue

            amino_acid = codon_to_aa[codon]
            bin_number = i // bin_size
            key = (amino_acid, bin_number)

            if key not in genome_counts:
                genome_counts[key] = Counter()

            genome_counts[key][codon] += 1

        if record_number % 5000 == 0:
            print(f"Processed {record_number:,} of {len(records):,} CDS records")

    return genome_counts


# Run the 30-nt analysis
counts_30 = aggregate_positional_codons(records, 30)

print("30-nt analysis complete!")
print("Total amino acid/bin combinations:", len(counts_30))
print("Example alanine counts in bin 0:", counts_30.get(("A", 0)))

# ==========================================
# CALCULATE MODAL CODONS AND FREQUENCIES
# ==========================================

def calculate_modal_codons(genome_counts):
    modal_results = []

    for (amino_acid, bin_number), codon_counts in genome_counts.items():

        total_observations = sum(codon_counts.values())

        # Find the most frequent synonymous codon
        modal_codon, modal_count = codon_counts.most_common(1)[0]

        modal_frequency = modal_count / total_observations

        modal_results.append({
            "amino_acid": amino_acid,
            "bin": bin_number,
            "modal_codon": modal_codon,
            "modal_count": modal_count,
            "total_observations": total_observations,
            "modal_frequency": modal_frequency
        })

    return modal_results


modal_30 = calculate_modal_codons(counts_30)

print("Modal codon results:", len(modal_30))
print("First five results:")

for result in modal_30[:5]:
    print(result)

# ==========================================
# EXPORT 30-NT MODAL CODON RESULTS
# ==========================================

output_file = output_dir / "modal_codons_30nt.csv"

fieldnames = [
    "amino_acid",
    "bin",
    "bin_start_nt",
    "bin_end_nt",
    "modal_codon",
    "modal_count",
    "total_observations",
    "modal_frequency"
]

with output_file.open("w", newline="") as csv_file:
    writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
    writer.writeheader()

    for result in modal_30:
        row = result.copy()
        row["bin_start_nt"] = result["bin"] * 30
        row["bin_end_nt"] = (result["bin"] + 1) * 30 - 1
        writer.writerow(row)

print("Export complete:", output_file)

# ==========================================
# PREPARE HEATMAP DATA
# ==========================================

import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# Consistent amino acid order
aa_order = list(amino_acids.keys())

# All codons represented in the analysis
codon_order = sorted(codon_to_aa.keys())

# Give each codon a unique numeric plotting ID
codon_to_id = {
    codon: index
    for index, codon in enumerate(codon_order)
}

# Determine the number of positional bins
num_bins = max(result["bin"] for result in modal_30) + 1

# Create an empty matrix: 20 amino acids x positional bins
heatmap_data = np.full(
    (len(aa_order), num_bins),
    np.nan
)

# Store codon labels in matching positions
codon_labels = {}

for result in modal_30:
    row = aa_order.index(result["amino_acid"])
    col = result["bin"]

    heatmap_data[row, col] = codon_to_id[result["modal_codon"]]
    codon_labels[(row, col)] = result["modal_codon"]

print("Heatmap dimensions:", heatmap_data.shape)
print("Number of codons represented:", len(codon_order))

# ==========================================
# GENERATE 30-NT CODON HEATMAP
# ==========================================

# Categorical color map: one color per codon
cmap = plt.get_cmap("turbo", len(codon_order))

fig, ax = plt.subplots(figsize=(24, 9))

image = ax.imshow(
    heatmap_data,
    aspect="auto",
    interpolation="nearest",
    cmap=cmap,
    vmin=0,
    vmax=len(codon_order) - 1
)

# Axis labels
ax.set_yticks(range(len(aa_order)))
ax.set_yticklabels(aa_order)

# Label x-axis in nucleotide positions
tick_positions = np.arange(0, num_bins, 100)
ax.set_xticks(tick_positions)
ax.set_xticklabels(tick_positions * 30)

ax.set_xlabel("CDS position (nucleotide)")
ax.set_ylabel("Amino acid")

ax.set_title(
    "Position-Dependent Synonymous Codon Usage in Drosophila melanogaster\n"
    "30-nucleotide bins"
)

# Add codon labels to cells
# Label every 10th bin initially to keep the figure readable
for (row, col), codon in codon_labels.items():
    if col % 10 == 0:
        ax.text(
            col,
            row,
            codon,
            ha="center",
            va="center",
            fontsize=5,
            color="black"
        )

plt.tight_layout()

# Save figure
heatmap_file = output_dir / "codon_heatmap_30nt.png"
plt.savefig(heatmap_file, dpi=300, bbox_inches="tight")

plt.show()

print("Heatmap saved:", heatmap_file)

# ==========================================
# MODAL CODON FREQUENCY HEATMAP
# ==========================================

frequency_data = np.full(
    (len(aa_order), num_bins),
    np.nan
)

for result in modal_30:
    row = aa_order.index(result["amino_acid"])
    col = result["bin"]

    frequency_data[row, col] = result["modal_frequency"]

fig, ax = plt.subplots(figsize=(24, 9))

image = ax.imshow(
    frequency_data,
    aspect="auto",
    interpolation="nearest",
    cmap="viridis",
    vmin=0,
    vmax=1
)

ax.set_yticks(range(len(aa_order)))
ax.set_yticklabels(aa_order)

tick_positions = np.arange(0, num_bins, 100)
ax.set_xticks(tick_positions)
ax.set_xticklabels(tick_positions * 30)

ax.set_xlabel("CDS position (nucleotide)")
ax.set_ylabel("Amino acid")

ax.set_title(
    "Modal Synonymous Codon Frequency Across CDS Position\n"
    "30-nucleotide bins"
)

colorbar = plt.colorbar(image, ax=ax)
colorbar.set_label("Modal codon frequency")

plt.tight_layout()

frequency_file = output_dir / "modal_frequency_heatmap_30nt.png"
plt.savefig(frequency_file, dpi=300, bbox_inches="tight")

plt.show()

print("Frequency heatmap saved:", frequency_file)

# ==========================================
# 60-NT POSITIONAL ANALYSIS
# ==========================================

counts_60 = aggregate_positional_codons(records, 60)

print("60-nt analysis complete!")
print("Total amino acid/bin combinations:", len(counts_60))

modal_60 = calculate_modal_codons(counts_60)

print("60-nt modal codon results:", len(modal_60))

print("First five 60-nt results:")
for result in modal_60[:5]:
    print(result)

# ==========================================
# PREPARE 60-NT HEATMAP DATA
# ==========================================

num_bins_60 = max(result["bin"] for result in modal_60) + 1

heatmap_data_60 = np.full(
    (len(aa_order), num_bins_60),
    np.nan
)

frequency_data_60 = np.full(
    (len(aa_order), num_bins_60),
    np.nan
)

codon_labels_60 = {}

for result in modal_60:
    row = aa_order.index(result["amino_acid"])
    col = result["bin"]

    heatmap_data_60[row, col] = codon_to_id[result["modal_codon"]]
    frequency_data_60[row, col] = result["modal_frequency"]

    codon_labels_60[(row, col)] = result["modal_codon"]


print("60-nt heatmap dimensions:", heatmap_data_60.shape)


# ==========================================
# 60-NT CODON IDENTITY HEATMAP
# ==========================================

fig, ax = plt.subplots(figsize=(24, 9))

cmap = plt.get_cmap("turbo", len(codon_order))

image = ax.imshow(
    heatmap_data_60,
    aspect="auto",
    interpolation="nearest",
    cmap=cmap,
    vmin=0,
    vmax=len(codon_order) - 1
)

ax.set_yticks(range(len(aa_order)))
ax.set_yticklabels(aa_order)

tick_positions = np.arange(0, num_bins_60, 50)
ax.set_xticks(tick_positions)
ax.set_xticklabels(tick_positions * 60)

ax.set_xlabel("CDS position (nucleotide)")
ax.set_ylabel("Amino acid")

ax.set_title(
    "Position-Dependent Synonymous Codon Usage in Drosophila melanogaster\n"
    "60-nucleotide bins"
)

for (row, col), codon in codon_labels_60.items():
    if col % 5 == 0:
        ax.text(
            col, row, codon,
            ha="center",
            va="center",
            fontsize=5,
            color="black"
        )

plt.tight_layout()

heatmap_file_60 = output_dir / "codon_heatmap_60nt.png"
plt.savefig(heatmap_file_60, dpi=300, bbox_inches="tight")
plt.show()

print("60-nt codon heatmap saved:", heatmap_file_60)


# ==========================================
# 60-NT MODAL FREQUENCY HEATMAP
# ==========================================

fig, ax = plt.subplots(figsize=(24, 9))

image = ax.imshow(
    frequency_data_60,
    aspect="auto",
    interpolation="nearest",
    cmap="viridis",
    vmin=0,
    vmax=1
)

ax.set_yticks(range(len(aa_order)))
ax.set_yticklabels(aa_order)

ax.set_xticks(tick_positions)
ax.set_xticklabels(tick_positions * 60)

ax.set_xlabel("CDS position (nucleotide)")
ax.set_ylabel("Amino acid")

ax.set_title(
    "Modal Synonymous Codon Frequency Across CDS Position\n"
    "60-nucleotide bins"
)

colorbar = plt.colorbar(image, ax=ax)
colorbar.set_label("Modal codon frequency")

plt.tight_layout()

frequency_file_60 = output_dir / "modal_frequency_heatmap_60nt.png"
plt.savefig(frequency_file_60, dpi=300, bbox_inches="tight")
plt.show()

print("60-nt frequency heatmap saved:", frequency_file_60)

# ==========================================
# DETECT POSITIONAL MODAL-CODON SWITCHES
# ==========================================

def detect_modal_switches(genome_counts, bin_size):
    switches = []

    for amino_acid in amino_acids:
        # Get all bins containing this amino acid
        bins = sorted(
            bin_number
            for aa, bin_number in genome_counts
            if aa == amino_acid
        )

        previous_bin = None
        previous_codon = None
        previous_frequency = None
        previous_support = None

        for bin_number in bins:
            codon_counts = genome_counts[(amino_acid, bin_number)]

            total = sum(codon_counts.values())
            highest_count = max(codon_counts.values())

            # Identify all codons tied for the highest count
            modal_codons = sorted(
                codon for codon, count in codon_counts.items()
                if count == highest_count
            )

            # Only compare consecutive bins with a unique modal codon
            if len(modal_codons) == 1:
                current_codon = modal_codons[0]
                current_frequency = highest_count / total

                if (
                    previous_bin is not None
                    and bin_number == previous_bin + 1
                    and current_codon != previous_codon
                ):
                    switches.append({
                        "amino_acid": amino_acid,
                        "previous_bin": previous_bin,
                        "current_bin": bin_number,
                        "switch_position_nt": bin_number * bin_size,
                        "previous_codon": previous_codon,
                        "current_codon": current_codon,
                        "previous_frequency": previous_frequency,
                        "current_frequency": current_frequency,
                        "previous_support": previous_support,
                        "current_support": total
                    })

                previous_bin = bin_number
                previous_codon = current_codon
                previous_frequency = current_frequency
                previous_support = total

            else:
                # A tied bin breaks the sequence of unambiguous comparisons
                previous_bin = None
                previous_codon = None
                previous_frequency = None
                previous_support = None

    return switches


# Analyze both resolutions
switches_30 = detect_modal_switches(counts_30, 30)
switches_60 = detect_modal_switches(counts_60, 60)

print("30-nt modal-codon switches:", len(switches_30))
print("60-nt modal-codon switches:", len(switches_60))

print("\nFirst five 30-nt switches:")
for switch in switches_30[:5]:
    print(switch)

print("\nFirst five 60-nt switches:")
for switch in switches_60[:5]:
    print(switch)

# ==========================================
# EXPORT MODAL-CODON SWITCHES
# ==========================================

switch_fields = [
    "amino_acid",
    "previous_bin",
    "current_bin",
    "switch_position_nt",
    "previous_codon",
    "current_codon",
    "previous_frequency",
    "current_frequency",
    "previous_support",
    "current_support"
]

for bin_size, switches in [(30, switches_30), (60, switches_60)]:
    switch_file = output_dir / f"modal_codon_switches_{bin_size}nt.csv"

    with switch_file.open("w", newline="") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=switch_fields)
        writer.writeheader()
        writer.writerows(switches)

    print("Switch results saved:", switch_file)

# ==========================================
# SUMMARIZE SWITCH STRENGTH
# ==========================================

def summarize_switches(switches):
    if not switches:
        print("No switches found.")
        return

    differences = [
        abs(s["current_frequency"] - s["previous_frequency"])
        for s in switches
    ]

    supports = [
        min(s["previous_support"], s["current_support"])
        for s in switches
    ]

    print("Total switches:", len(switches))
    print("Mean frequency difference:", sum(differences) / len(differences))
    print("Median frequency difference:", sorted(differences)[len(differences) // 2])
    print("Mean minimum support:", sum(supports) / len(supports))

    # How many switches have a frequency difference of at least 10 percentage points?
    strong_switches = sum(d >= 0.10 for d in differences)

    print("Switches with >= 0.10 frequency difference:", strong_switches)


print("\n30-NT SWITCH SUMMARY")
summarize_switches(switches_30)

print("\n60-NT SWITCH SUMMARY")
summarize_switches(switches_60)
def aggregate_first_600nt(records, bin_size=30):
    focused_counts = {}

    for header, sequence in records:
        sequence = sequence.upper()

        # Only analyze the first 600 nucleotides
        sequence = sequence[:600]

        for i in range(0, len(sequence) - 2, 3):
            codon = sequence[i:i+3]

            if codon not in codon_to_aa:
                continue

            amino_acid = codon_to_aa[codon]
            bin_number = i // bin_size

            key = (amino_acid, bin_number)

            if key not in focused_counts:
                focused_counts[key] = Counter()

            focused_counts[key][codon] += 1

    return focused_counts
# Focused analysis: first 600 nucleotides
counts_600nt = aggregate_first_600nt(records)

print("\nFirst 600 nt analysis:")
print(f"Total amino acid/bin combinations: {len(counts_600nt):,}")
print(f"Number of positional bins: 20")
modal_codons_600nt = calculate_modal_codons(counts_600nt)

print("\nFirst 600 nt modal codons:")
print(f"Total modal codon results: {len(modal_codons_600nt)}")

for result in modal_codons_600nt[:10]:
    print(result)
    # plt.show()

# ==========================================
# DETECT CODON SWITCHES IN FIRST 600 NT
# ==========================================

switches_600nt = detect_modal_switches(counts_600nt, 30)

print("\nFirst 600 nt modal-codon switches:")
print("Total switches:", len(switches_600nt))

for switch in switches_600nt:
    print(switch)


# ==========================================
# EXPORT FIRST 600 NT SWITCH RESULTS
# ==========================================

switch_file_600nt = output_dir / "modal_codon_switches_first_600nt.csv"

with switch_file_600nt.open("w", newline="") as csv_file:
    writer = csv.DictWriter(csv_file, fieldnames=switch_fields)
    writer.writeheader()
    writer.writerows(switches_600nt)

print("First 600 nt switch results saved:", switch_file_600nt)


# ==========================================
# EXPORT FIRST 600 NT MODAL CODONS
# ==========================================

modal_file_600nt = output_dir / "modal_codons_first_600nt.csv"

focused_fields = [
    "amino_acid",
    "bin",
    "bin_start_nt",
    "bin_end_nt",
    "modal_codon",
    "modal_count",
    "total_observations",
    "modal_frequency"
]

with modal_file_600nt.open("w", newline="") as csv_file:
    writer = csv.DictWriter(csv_file, fieldnames=focused_fields)
    writer.writeheader()

    for result in modal_codons_600nt:
        row = result.copy()
        row["bin_start_nt"] = result["bin"] * 30
        row["bin_end_nt"] = (result["bin"] + 1) * 30 - 1
        writer.writerow(row)

print("First 600 nt modal codons saved:", modal_file_600nt)

import numpy as np
import matplotlib.pyplot as plt

modal_codons_600nt = calculate_modal_codons(counts_600nt)

amino_acid_order = list(amino_acids.keys())

heatmap_data = np.zeros((20, 20))

for result in modal_codons_600nt:
    row = amino_acid_order.index(result["amino_acid"])
    column = result["bin"]
    heatmap_data[row, column] = result["modal_frequency"]

plt.figure(figsize=(14, 8))
plt.imshow(heatmap_data, aspect="auto", cmap="viridis", vmin=0, vmax=1)

plt.yticks(range(20), amino_acid_order)
plt.xticks(range(20), [f"{i*30}-{(i+1)*30}" for i in range(20)], rotation=45)

plt.xlabel("Position along CDS (nucleotides)")
plt.ylabel("Amino acid")
plt.title("Modal Codon Frequency Across First 600 nt")

plt.colorbar(label="Modal codon frequency")
plt.tight_layout()

heatmap_file_600nt = output_dir / "modal_frequency_heatmap_first600nt.png"
plt.savefig(heatmap_file_600nt, dpi=300, bbox_inches="tight")
print("20x20 heatmap saved:", heatmap_file_600nt)
plt.show()
