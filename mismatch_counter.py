"""Counts mismatches and indels within the coding region of a pairwise alignment file."""

import sys

path = sys.argv[1]
with open(path) as f:
    lines = [l.rstrip("\n") for l in f]

ref = lines[2]
mid = lines[3]
qry = lines[4]

# Build the ungapped reference and map each nucleotide position to its alignment column index.
ref_letters = []
align_map = []
for idx, base in enumerate(ref):
    if base in "ACGT":
        ref_letters.append(base)
        align_map.append(idx)
ref_letters = ''.join(ref_letters)

start_nt = ref_letters.find("ATG")
if start_nt == -1:
    raise RuntimeError("No ATG found in reference")

stop_nt = -1
for i in range(start_nt + 3, len(ref_letters), 3):
    if ref_letters[i:i+3] in ("TAA", "TAG", "TGA"):
        stop_nt = i
        break
if stop_nt == -1:
    raise RuntimeError("No in-frame stop codon found")

start_ai = align_map[start_nt]
stop_ai = align_map[stop_nt + 2]  # include the 3rd base of the stop codon

count = 0
for i in range(start_ai, stop_ai + 1):
    if mid[i] == 'x' or ref[i] == '_' or qry[i] == '_':
        count += 1

print(count)
