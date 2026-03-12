"""Translates SARS-CoV-2 and Pfizer mRNA spike nucleotide sequences to amino acid sequences."""

import requests
from textwrap import wrap

url = "https://raw.githubusercontent.com/zhanxw/anno/master/codon.txt"
resp = requests.get(url)
codon_lines = [line.strip() for line in resp.text.splitlines() if line and not line.startswith("#")]

CODON_TABLE = {}
for line in codon_lines:
    parts = line.split()
    if len(parts) >= 3:
        codon, aa_letter = parts[0].upper(), parts[2]
        if aa_letter in ["Stp", "Stop", "O"]:
            CODON_TABLE[codon] = "*"
        else:
            CODON_TABLE[codon] = aa_letter

def read_fasta(path):
    """Read a FASTA file and return the header and full sequence.

    Args:
        path: Path to the FASTA file.

    Returns:
        Tuple of (header_string, uppercase_sequence_string).
    """
    header = None
    seq_parts = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                seq_parts.append(line)
    return header, "".join(seq_parts).upper()


def translate_dna(seq, stop_at_stop=False):
    """Translate a DNA sequence into an amino acid sequence.

    Args:
        seq: Uppercase DNA string.
        stop_at_stop: If True, translation halts at the first stop codon.

    Returns:
        Amino acid sequence string.
    """
    aa_seq = []
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        aa = CODON_TABLE.get(codon, "X")
        aa_seq.append(aa)
        if stop_at_stop and aa == "*":
            break
    return "".join(aa_seq)


def translate_pfizer(seq):
    """Translate a Pfizer mRNA sequence starting from the first ATG codon.

    Args:
        seq: Uppercase DNA/RNA string.

    Returns:
        Amino acid sequence string up to and including the first stop codon.

    Raises:
        ValueError: If no ATG start codon is found.
    """
    start = seq.find("ATG")
    if start == -1:
        raise ValueError("No start codon (ATG) found in Pfizer sequence!")
    seq = seq[start:]
    return translate_dna(seq, stop_at_stop=True)


def write_fasta(path, header, seq):
    """Write a single FASTA record to a file with 70-character line wrapping.

    Args:
        path: Output file path.
        header: Sequence identifier (without the leading '>').
        seq: Sequence string.
    """
    with open(path, "w") as f:
        f.write(f">{header}\n")
        for line in wrap(seq, 70):
            f.write(line + "\n")


sars_header, sars_seq = read_fasta("sars_spike_protein.fna")
pfizer_header, pfizer_seq = read_fasta("pfizer_mrna.fna")

sars_aa = translate_dna(sars_seq)
pfizer_aa = translate_pfizer(pfizer_seq)

write_fasta("sars_spike_protein.aa", sars_header, sars_aa)
write_fasta("pfizer_mrna.aa", pfizer_header, pfizer_aa)

print("Translation complete! Files written:")
print(" - sars_spike_protein.aa")
print(" - pfizer_mrna.aa")
