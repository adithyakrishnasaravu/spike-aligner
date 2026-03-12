"""Pairwise alignment of SARS-CoV-2 and Pfizer mRNA spike protein amino acid sequences."""

match_score = 1
mismatch_penalty = -1
gap_penalty = -2

def read_aa_sequence(filename):
    """Reads a FASTA-style amino acid file and returns a clean sequence string."""
    seq = []
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('>'):
                continue
            seq.append(line)
    return "".join(seq)

sars = read_aa_sequence("sars_spike_protein.aa")
pfizer = read_aa_sequence("pfizer_mrna.aa")

assert len(sars) == len(pfizer), "Sequences must be equal length for pairwise comparison."

score = 0
matches = 0
mismatches = 0

for a, b in zip(sars, pfizer):
    if a == b:
        score += match_score
        matches += 1
    else:
        score += mismatch_penalty
        mismatches += 1

percent_identity = matches / len(sars) * 100

with open("alignment_output.txt", "w") as out:
    out.write(">SARS_CoV_2_spike_protein\n")
    out.write(sars + "\n")
    out.write(">Pfizer_mRNA_vaccine\n")
    out.write(pfizer + "\n\n")
    out.write(f"Alignment score = {score}\n")
    out.write(f"Matches = {matches}\n")
    out.write(f"Mismatches = {mismatches}\n")
    out.write(f"Percent identity = {percent_identity:.4f}%\n")
