#!/usr/bin/env python3
"""
Split a multi-FASTA file by chromosome

Takes a consensus FASTA with all chromosomes and writes one file per
chromosome, <output_dir>/chr<N>.fa. Used in the alignment generation workflow
for GERP preprocessing. Records are matched by name, with or without a "chr"
prefix (">1" and ">chr1" both match chromosome "1").

Run as a Snakemake script (rule split_by_chromosome), which provides
snakemake.input, snakemake.params.outdir and snakemake.params.chromosomes.

Author: Julia Höglund
Date: 2026-02-27
"""

from pathlib import Path

from Bio import SeqIO


def split_fasta_by_chromosome(input_fasta, output_dir, chromosomes):
    """
    Write every requested chromosome of a multi-FASTA to its own file.
    :param input_fasta: str, multi-FASTA with all chromosomes
    :param output_dir: str, directory to write chr<N>.fa files to
    :param chromosomes: list of str, chromosome names without "chr" prefix
    :return: list of str, chromosomes written
    """
    wanted = {str(chrom) for chrom in chromosomes}
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    written = set()
    for record in SeqIO.parse(input_fasta, "fasta"):
        chrom = record.id[3:] if record.id.startswith("chr") else record.id
        if chrom in wanted and chrom not in written:
            SeqIO.write(record, out_dir / f"chr{chrom}.fa", "fasta")
            written.add(chrom)

    missing = sorted(wanted - written)
    if missing:
        raise ValueError(f"Chromosome(s) {missing} not found in {input_fasta}")
    return sorted(written)


if __name__ == "__main__":
    split_fasta_by_chromosome(snakemake.input[0], snakemake.params.outdir, snakemake.params.chromosomes)
