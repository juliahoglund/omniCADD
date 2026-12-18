#!/usr/bin/env python3
"""
Prune alignment columns where the first (reference) record has a gap.

Streams the FASTA one record at a time and filters each sequence with
itertools.compress, instead of indexing Biopython Seq objects per column.

Modified by: Julia Höglund 2025-03-05
Rewritten for speed: 2026-10-04
"""

import gzip
import sys
from itertools import compress

__author__ = "Andreas Wilm"
__version__ = "0.2"
__email__ = "andreas.wilm@gmail.com"
__license__ = "The MIT License (MIT)"


def read_fasta(handle):
    """Yield (record_id, sequence) from a FASTA handle, one record at a time."""
    header = None
    parts = []
    for line in handle:
        line = line.rstrip()
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(parts)
            fields = line[1:].split()
            header = fields[0] if fields else ""
            parts = []
        elif header is not None:
            parts.append(line)
    if header is not None:
        yield header, "".join(parts)


def prune_aln(handle, fh_out):
    """Write every record restricted to the columns the first record keeps."""
    mask = None
    for record_id, seq in read_fasta(handle):
        if mask is None:
            mask = [c != "-" for c in seq]
        elif len(seq) != len(mask):
            sys.exit(
                f"ERROR: sequence {record_id} has length {len(seq)}, "
                f"expected {len(mask)} (alignment is not rectangular)"
            )
        fh_out.write(f">{record_id}\n")
        fh_out.write("".join(compress(seq, mask)) + "\n")


def main():
    """Main function to handle file input and output."""
    mfile = sys.argv[1]  # fasta file
    file_h = sys.argv[2]  # output file

    with (gzip.open(mfile, "rt") if mfile.endswith(".gz") else open(mfile, "r")) as ofile, open(file_h, "w") as outfile:
        prune_aln(ofile, outfile)


if __name__ == "__main__":
    main()
