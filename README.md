# spike-aligner

Aligns SARS-CoV-2 spike protein mRNA sequences against Pfizer and Moderna vaccine constructs using a from-scratch Needleman-Wunsch implementation.

## Overview

The Pfizer and Moderna COVID-19 vaccines encode a codon-optimised version of the SARS-CoV-2 spike protein. This project quantifies exactly how much the vaccine mRNA sequences diverge from the wild-type viral sequence by performing global and semi-global nucleotide alignments, computing GC content, translating sequences to amino acids, and counting mismatches within the coding region.

## Tech Stack

- **Python 3** — core language
- Needleman-Wunsch algorithm — O(n·m) dynamic programming with configurable match/mismatch/gap scores and optional terminal-gap-free (semi-global) mode
- `requests` — fetches codon table from remote URL for translation
- `textwrap` — FASTA-format line wrapping
- FASTA inputs: `sars_spike_protein.fna`, `pfizer_mrna.fna`, `moderna_mrna.fna`

## Project Structure

```
spike-aligner/
├── aligner.py           # CLI Needleman-Wunsch aligner; supports --ignore_outer_gaps flag
├── gc_count.py          # Computes GC% for SARS-CoV-2 and Pfizer spike sequences
├── translate_spike.py   # Translates nucleotide FASTA to amino acid FASTA (.aa files)
├── global_alignment.py  # Direct pairwise score/identity comparison of two .aa files
├── mismatch_counter.py  # Counts mismatches and indels within the ORF of an alignment file
├── sars_spike_protein.fna  # SARS-CoV-2 spike nucleotide sequence
├── pfizer_mrna.fna         # Pfizer BNT162b2 mRNA spike sequence
├── moderna_mrna.fna        # Moderna mRNA-1273 spike sequence
├── question2_output.txt    # Standard global alignment output
├── question3_output.txt    # Semi-global alignment output
└── question8_output.txt    # Extended alignment result
```

## Usage

```bash
# Global alignment (standard)
python aligner.py \
  -q pfizer_mrna.fna \
  -r sars_spike_protein.fna \
  -o question2_output.txt \
  -g -2 -p -1 -m 1

# Semi-global alignment (terminal gaps free)
python aligner.py \
  -q pfizer_mrna.fna \
  -r sars_spike_protein.fna \
  -o question3_output.txt \
  -g -2 -p -1 -m 1 \
  --ignore_outer_gaps

# GC content
python gc_count.py

# Translate to amino acids, then compare
python translate_spike.py
python global_alignment.py

# Count mismatches in ORF
python mismatch_counter.py question2_output.txt
```

## Results / Output

Each alignment file contains the score, reference header, aligned reference, midline (`|` matches, `x` mismatches), aligned query, and query header. `global_alignment.py` reports alignment score, match count, mismatch count, and percent identity between the SARS-CoV-2 and Pfizer spike amino acid sequences. `mismatch_counter.py` prints the total number of substitutions and indels within the ATG-to-stop coding region.
