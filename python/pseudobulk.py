"""Sum Replogle essential-screen raw counts by target gene and replicate."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np


def labels(group, name):
    codes = group[name][:]
    categories = group["__categories"][name].asstr()[:]
    if np.any(codes < 0) or np.any(codes >= len(categories)):
        raise ValueError(f"Invalid category in {group.name}/{name}")
    return categories[codes]


def write_table(path, columns, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def aggregate(source, destination):
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(source) as data, TemporaryDirectory(dir=destination.parent) as tmp:
        out = Path(tmp) / "pseudobulk"
        out.mkdir()
        obs, var = data["obs"], data["var"]
        batches, batch_index = np.unique(obs["gem_group"][:], return_inverse=True)
        if len(batches) < 3 or not np.issubdtype(batches.dtype, np.integer):
            raise ValueError("Three or more numeric gem_group batches are required")
        genes = var["gene_id"].asstr()[:]
        gene_names = labels(var, "gene_name")
        symbols = labels(obs, "gene")
        ids = labels(obs, "gene_id")
        missing = ids == "nan"
        for symbol in np.unique(symbols[missing]):
            matches = np.union1d(ids[(symbols == symbol) & ~missing], genes[gene_names == symbol])
            if len(matches) > 1:
                raise ValueError(f"Ambiguous gene ID for {symbol}")
            ids[missing & (symbols == symbol)] = matches[0] if len(matches) else symbol
        targets, target_index = np.unique(ids, return_inverse=True)
        lookup = dict(zip(targets[target_index], symbols))
        if not np.array_equal(np.array([lookup[t] for t in targets])[target_index], symbols):
            raise ValueError("Inconsistent target gene names")
        if lookup.get("non-targeting") != "non-targeting":
            raise ValueError("Missing non-targeting controls")

        if len(set(genes)) != len(genes):
            raise ValueError("Duplicate expression gene IDs")
        groups = 3 * target_index + batch_index % 3
        cells = np.bincount(groups, minlength=3 * len(targets))
        matrix = data["X"]
        if matrix.shape != (len(groups), len(genes)):
            raise ValueError("Count matrix and annotation dimensions differ")
        totals = np.zeros((len(cells), len(genes)), dtype=np.int64)
        for start in range(0, len(groups), 1024):
            chunk = matrix[start:start + 1024]
            if not np.isfinite(chunk).all() or (chunk < 0).any() or (chunk != np.floor(chunk)).any():
                raise ValueError("X must contain nonnegative integer raw counts")
            np.add.at(totals, groups[start:start + len(chunk)], chunk.astype(np.int64))

        present = np.flatnonzero(cells)
        if totals.max() > np.iinfo(np.int32).max:
            raise OverflowError("Pseudobulk count exceeds the 32-bit integer limit")
        with (out / "counts.i32").open("wb") as stream:
            for group in present:
                totals[group].astype("<i4").tofile(stream)
        write_table(out / "genes.tsv", ("gene_id", "gene"), zip(genes, gene_names))
        write_table(out / "batches.tsv", ("gem_group", "replicate"),
                    ((batch, i % 3 + 1) for i, batch in enumerate(batches)))
        write_table(out / "samples.tsv", ("target_id", "target", "replicate", "cells"),
                    ((targets[i // 3], lookup[targets[i // 3]], i % 3 + 1, cells[i]) for i in present))
        out.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    aggregate(args.source, args.destination)
