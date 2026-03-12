"""Computes and prints GC content percentage for SARS-CoV-2 and Pfizer mRNA spike sequences."""

def gc_content(seq):
    """Compute the GC percentage of a nucleotide sequence.

    Args:
        seq: Nucleotide string (case-insensitive, whitespace is stripped).

    Returns:
        GC percentage as a float between 0 and 100.
    """
    seq = seq.upper().replace('\n', '').replace(' ', '')
    gc_count = seq.count('G') + seq.count('C')
    return (gc_count / len(seq)) * 100

with open("sars_spike_protein.fna") as f:
    sars_seq = "".join(line.strip() for line in f if not line.startswith(">"))

with open("pfizer_mrna.fna") as f:
    pfizer_seq = "".join(line.strip() for line in f if not line.startswith(">"))

print("SARS-CoV-2 spike GC%:", round(gc_content(sars_seq), 2))
print("Pfizer mRNA spike GC%:", round(gc_content(pfizer_seq), 2))
