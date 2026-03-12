"""Needleman-Wunsch global sequence aligner for FASTA nucleotide sequences."""

import argparse

def read_fasta(path):
    """Read the first record from a FASTA file.

    Args:
        path: Path to the FASTA file.

    Returns:
        Tuple of (header_line, sequence_string).

    Raises:
        ValueError: If no FASTA header is found.
    """
    header = None
    seq_parts = []
    with open(path, 'r') as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is None:
                    header = line
            else:
                seq_parts.append(line.upper().replace(' ', ''))
    if header is None:
        raise ValueError("No FASTA header found in the file.")
    sequence = ''.join(seq_parts)
    return header, sequence

def needleman_wunsch(q, r, match, mismatch, gap, ignore_outer):
    """Run the Needleman-Wunsch global alignment algorithm.

    Args:
        q: Query sequence string.
        r: Reference sequence string.
        match: Score awarded for a matching character pair.
        mismatch: Penalty applied for a mismatching character pair.
        gap: Penalty applied for a gap (insertion or deletion).
        ignore_outer: When True, terminal gaps are not penalised (semi-global mode).

    Returns:
        Tuple of (alignment_score, aligned_query, midline, aligned_reference).
    """
    n = len(q)
    m = len(r)

    scores = [[0] * (m + 1) for _ in range(n + 1)]
    traceback = [[None] * (m + 1) for _ in range(n + 1)]  # 'D' diagonal, 'U' up, 'L' left

    if ignore_outer:
        for i in range(1, n+1):
            scores[i][0] = 0
            traceback[i][0] = 'U'
        for j in range(1, m+1):
            scores[0][j] = 0
            traceback[0][j] = 'L'
    else:
        for i in range(1, n+1):
            scores[i][0] = scores[i-1][0] + gap
            traceback[i][0] = 'U'
        for j in range(1, m+1):
            scores[0][j] = scores[0][j-1] + gap
            traceback[0][j] = 'L'

    for i in range(1, n+1):
        qi = q[i-1]
        for j in range(1, m+1):
            rj = r[j-1]
            s_diag = scores[i-1][j-1] + (match if qi == rj else mismatch)
            s_up = scores[i-1][j] + gap
            s_left = scores[i][j-1] + gap
            best = s_diag
            tb = 'D'

            if s_up > best:
                best = s_up
                tb = 'U'
            if s_left > best:
                best = s_left
                tb = 'L'
            scores[i][j] = best
            traceback[i][j] = tb

    if ignore_outer:
        end_i, end_j, best = n, m, float('-inf')
        for j in range(0, m+1):
            if scores[n][j] > best:
                best = scores[n][j]
                end_i, end_j = n, j
        for i in range(0, n+1):
            if scores[i][m] > best:
                best = scores[i][m]
                end_i, end_j = i, m
        sc = scores[end_i][end_j]
        i, j = end_i, end_j
    else:
        sc = scores[n][m]
        i, j = n, m


    align_q = []
    align_r = []
    mid = []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and traceback[i][j] == 'D':
            qi = q[i-1]; rj = r[j-1]
            align_q.append(qi)
            align_r.append(rj)
            mid.append('|' if qi == rj else 'x')
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or traceback[i][j] == 'U'):
            qi = q[i-1]
            align_q.append(qi)
            align_r.append('_')
            mid.append(' ')
            i -= 1
        else:
            rj = r[j-1]
            align_q.append('_')
            align_r.append(rj)
            mid.append(' ')
            j -= 1

        # If ignoring outer gaps, allow early stop when reaching first row/col of the chosen edge
        if ignore_outer and (i == 0 or j == 0):
            while i > 0:
                align_q.append(q[i-1])
                align_r.append('_')
                mid.append(' ')
                i -= 1
            while j > 0:
                align_q.append('_')
                align_r.append(r[j-1])
                mid.append(' ')
                j -= 1

    align_q.reverse()
    align_r.reverse()
    mid.reverse()
    return sc, ''.join(align_q), ''.join(mid), ''.join(align_r)

def write_output(path, score, ref_header, ref_aln, midline, qry_aln, qry_header):
    """Write alignment results to a plain-text file.

    Args:
        path: Output file path.
        score: Alignment score integer.
        ref_header: FASTA header of the reference sequence.
        ref_aln: Aligned reference string (with gap characters).
        midline: Midline string showing matches ('|') and mismatches ('x').
        qry_aln: Aligned query string (with gap characters).
        qry_header: FASTA header of the query sequence.
    """
    with open(path, 'w') as out:
        out.write(f"{score}\n")
        out.write(f"{ref_header}\n")
        out.write(f"{ref_aln}\n")
        out.write(f"{midline}\n")
        out.write(f"{qry_aln}\n")
        out.write(f"{qry_header}\n")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-q', '--query', required=True, type=str)
    parser.add_argument('-r', '--reference', required=True, type=str)
    parser.add_argument('-o', '--output', required=True, type=str)
    parser.add_argument('-g', '--gap_penalty', required=True, type=int)
    parser.add_argument('-p', '--mismatch', required=True, type=int)
    parser.add_argument('-m', '--match_score', required=True, type=int)
    parser.add_argument('--ignore_outer_gaps', action='store_true')
    args = parser.parse_args()

    qry_header, qry_seq = read_fasta(args.query)
    ref_header, ref_seq = read_fasta(args.reference)

    score, aln_q, midline, aln_r = needleman_wunsch(
        qry_seq, ref_seq,
        match=args.match_score,
        mismatch=args.mismatch,
        gap=args.gap_penalty,
        ignore_outer=args.ignore_outer_gaps
    )

    write_output(args.output, score, ref_header, aln_r, midline, aln_q, qry_header)

if __name__ == "__main__":
    main()
