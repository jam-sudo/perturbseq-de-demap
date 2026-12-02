"""Recover pooled raw counts from the K562 genome-wide mean profiles."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from pseudobulk import labels, write_table


def pooled_counts(row, n):
    counts = np.rint(row.astype(np.float64) * n)
    if np.any(counts < 0) or not np.isfinite(counts).all() or counts.max() > np.iinfo(np.int32).max:
        raise ValueError("Invalid pooled count")
    if not np.array_equal((counts / n).astype(row.dtype), row):
        raise ValueError("Cell count does not reproduce the released profile")
    return counts.astype("<i4")


def control_size(row, unfiltered):
    candidates = np.arange(1, unfiltered + 1)
    for value in np.unique(row[row > 0]):
        recovered = (np.rint(candidates * float(value)) / candidates).astype(row.dtype)
        candidates = candidates[recovered == value]
        if len(candidates) <= 1:
            break
    if len(candidates) != 1:
        raise ValueError("Cannot identify a unique filtered control cell count")
    return int(candidates[0])


def prepare(source, destination, first_profile=False):
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(source) as data, TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "bulk"
        stage.mkdir()
        names = data["obs/gene_transcript"].asstr()[:]
        sizes = data["obs/num_cells_filtered"][:]
        bounds = data["obs/num_cells_unfiltered"][:]
        genes = data["var/gene_id"].asstr()[:]
        symbols = labels(data["var"], "gene_name")
        matrix = data["X"]
        if matrix.shape != (len(names), len(genes)) or len(set(genes)) != len(genes):
            raise ValueError("Invalid expression matrix dimensions or gene IDs")
        targets = []
        selected = {}
        controls = []
        for i, name in enumerate(names):
            fields = name.split("_")
            symbol, gene = fields[1], fields[-1]
            if gene == "nan":
                matches = genes[symbols == symbol]
                if len(matches) > 1:
                    raise ValueError(f"Ambiguous expression gene for {symbol}")
                gene = matches[0] if len(matches) else symbol
            targets.append((gene, symbol))
            if gene == "non-targeting":
                controls.append(i)
            elif not np.isfinite(sizes[i]):
                raise ValueError(f"Missing target cell count for {name}")
            elif gene not in selected or (not first_profile and sizes[i] > sizes[selected[gene]]):
                selected[gene] = i
        if not controls:
            raise ValueError("Missing non-targeting controls")
        rows = []
        with (stage / "counts.i32").open("wb") as stream:
            for i in sorted([*selected.values(), *controls]):
                row = matrix[i]
                missing = not np.isfinite(sizes[i])
                n = control_size(row, bounds[i]) if missing else int(sizes[i])
                if not 0 < n <= bounds[i] or (not missing and n != sizes[i]):
                    raise ValueError(f"Invalid filtered cell count for {names[i]}")
                pooled_counts(row, n).tofile(stream)
                rows.append((*targets[i], names[i], n, missing))
        write_table(stage / "samples.tsv", ("target_id", "target", "profile", "cells", "inferred_cells"), rows)
        write_table(stage / "genes.tsv", ("gene_id", "gene"), zip(genes, symbols))
        stage.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--first-profile", action="store_true", help="Keep the first target profile in file order")
    args = parser.parse_args()
    prepare(args.source, args.destination, args.first_profile)
