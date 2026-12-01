#!/usr/bin/env python3
# -*- coding: ASCII -*-

"""
:Author: Job van Schipstal
:Contact: job.vanschipstal@wur.nl
:Date: 7-12-2023
:Usage: see fold_data.py --help

Loads model chunks from npz files, and the y variable from the metadata csv.
Merges chunks and determines the folds.
Each fold is then written to a separate file.
"""

# Import dependencies
import sys
from argparse import ArgumentParser
from pathlib import Path

from concurrent.futures import ThreadPoolExecutor

import numpy
import pandas
from scipy.sparse import load_npz, vstack
from sklearn.model_selection import StratifiedKFold
import logging

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

parser = ArgumentParser(description=__doc__)
parser.add_argument("-i", "--input",
                    help="variants, npz file(s), at least one should be provided. "
                         "It is expected that there are .meta.csv.gz and columns.csv files present as well",
                    type=str,
                    required=True,
                    nargs="+")
parser.add_argument("-o", "--output",
                    help="output fold files, the amount of files provided equals the number of folds, "
                         "would not recommend going lower as 4",
                    type=str,
                    required=True,
                    nargs="+")
parser.add_argument("-n", "--n-jobs",
                    help="int, number of jobs for training the models (default 0, as many as needed, "
                         "limited to half the total cores of the device)",
                    type=int,
                    default=0)
parser.add_argument("-m", "--module",
                    help="location of helper script (optional), not needed if in the same folder",
                    type=str,
                    required=False)

args = parser.parse_args()

# Load helper functions.
# Snakemake caching makes this more complicated,
# have to enable importing from another folder
if args.module:
    # str(): sys.path entries must be strings, a Path object is silently ignored by the importer
    sys.path.append(str(Path(args.module).resolve().parent))
from data_helper import read_columns, save_npz_with_meta  # noqa: E402


def read_meta(file: str) -> pandas.DataFrame:
    """
    Read the metadata csv that belongs to an npz file.
    :param file: str, the npz file, metadata is expected in file + ".meta.csv.gz"
    :return: pandas dataframe, metadata
    """
    return pandas.read_csv(file + ".meta.csv.gz", sep=',', na_values=['-'], header=0, low_memory=False)


def check_columns(infiles: list[str]) -> list[str]:
    """
    Read the columns file of every input, exit if they are not identical.
    :param infiles: list of str, npz files
    :return: list of str, the shared column names
    """
    cols = None
    for file in infiles:
        new_cols = read_columns(file + ".columns.csv")
        if not cols:
            cols = new_cols
        elif cols != new_cols:
            sys.exit(f"Columns for file {file} differ from those of the previously read infile(s), "
                     f"lengths: {len(new_cols)} vs {len(cols)}")
    return cols


def assign_folds(y: numpy.ndarray, n_folds: int) -> numpy.ndarray:
    """
    Stratified fold number for every row. StratifiedKFold only looks at the labels (and the number
    of rows), so the data matrix is not needed to decide the folds.
    :param y: numpy array, label of every row
    :param n_folds: int, number of folds
    :return: numpy array, fold number (0 .. n_folds - 1) per row
    """
    fold_of_row = numpy.empty(len(y), dtype=numpy.int16)
    skf = StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=0)
    for fold, (_, test_index) in enumerate(skf.split(numpy.zeros(len(y)), y)):
        fold_of_row[test_index] = fold
    return fold_of_row


def fold_data(infiles: list[str], outfiles: list[str]) -> None:
    """
    Split the data from the input files into stratified folds and write each fold to its own file.

    Memory-lean: the folds are decided from the metadata alone. Each fold is then built on its
    own: the input matrices are read one at a time, only the rows that belong to this fold are
    kept, and the fold is stacked and written before its memory is released. A worker therefore
    holds about 2/n_folds of the dataset (the kept rows, plus the stacked copy), and the input
    files are read once per fold. The number of folds built at the same time is --n-jobs, so
    lowering it lowers peak memory (roughly n_jobs * 2 / n_folds times the dataset size).
    Rows keep their original order within each fold.
    :param infiles: list of str, files to load data from
    :param outfiles: list of str, files to write folds to
    :return: None, written to file
    """
    n_folds = len(outfiles)
    n_jobs = args.n_jobs if args.n_jobs != 0 else n_folds

    try:
        columns = check_columns(infiles)

        logging.info("Reading metadata")
        meta_parts = [read_meta(file) for file in infiles]
        row_counts = [len(meta_part) for meta_part in meta_parts]
        meta_data = pandas.concat(meta_parts, axis=0)
        del meta_parts
        y = meta_data[["y"]].to_numpy(dtype="float").flatten()

        logging.info("Creating stratified folds")
        fold_of_row = assign_folds(y, n_folds)
        del y

        def build_fold(fold: int) -> None:
            logging.info(f"Building fold {fold}")
            pieces = []
            offset = 0
            for file, n_rows in zip(infiles, row_counts):
                block = load_npz(file).tocsr()
                if block.shape[0] != n_rows:
                    raise ValueError(f"{file} has {block.shape[0]} rows but its metadata has {n_rows}")
                rows = numpy.flatnonzero(fold_of_row[offset:offset + n_rows] == fold)
                pieces.append(block[rows, :])
                offset += n_rows
                del block
            data = vstack(pieces, format="csr")
            del pieces
            rows = numpy.flatnonzero(fold_of_row == fold)
            save_npz_with_meta(outfiles[fold], data, meta_data.iloc[rows, :], columns)
            logging.info(f"Fold {fold} written")

        with ThreadPoolExecutor(max_workers=n_jobs) as executor:
            list(executor.map(build_fold, range(n_folds)))  # list() re-raises worker exceptions
        logging.info("Folds successfully written to files")
    except Exception:
        logging.exception("An error occurred")
        sys.exit(1)


if __name__ == '__main__':
    logging.info("Starting fold_data script")
    fold_data(args.input, args.output)
    logging.info("fold_data script finished")
