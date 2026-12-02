"""Sample control cells at matched sizes and subsample high-count K562 targets."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from pseudobulk import labels, write_table


def eligible_sizes(results, screen):
    with (results / "conservation" / f"{screen}_targets.tsv").open() as stream:
        return {row["target_id"]: sum(int(row[f"cells_rep{i}"]) for i in (1, 2, 3))
                for row in csv.DictReader(stream, delimiter="\t") if row["included"] == "TRUE"}


def read_cells(data, mask):
    matrix = data["X"]
    cells = np.empty((mask.sum(), matrix.shape[1]), dtype=np.int32)
    offset = 0
    for start in range(0, len(mask), 1024):
        keep = mask[start:start + 1024]
        if keep.any():
            block = matrix[start:start + len(keep)][keep]
            if not np.all((block >= 0) & (block <= np.iinfo(np.int32).max) & (block == np.floor(block))):
                raise ValueError("Invalid raw counts")
            cells[offset:offset + len(block)] = block
            offset += len(block)
    return cells


def write_counts(stream, counts):
    if counts.max() > np.iinfo(np.int32).max:
        raise OverflowError("Pooled count exceeds int32")
    counts.astype("<i4").tofile(stream)


def sample_controls(cells, sizes, median_target, folder):
    minimum, maximum = min(sizes), max(sizes)
    grid = {minimum, maximum, median_target}
    step = 0
    while minimum * 2 ** (step / 2) < maximum:
        grid.add(round(minimum * 2 ** (step / 2)))
        step += 1
    grid = sorted(grid)
    rng = np.random.default_rng(20261117)
    with (folder / "controls.i32").open("wb") as stream:
        for _ in range(200):
            indices = rng.choice(len(cells), grid[-1], replace=False)
            pooled = np.zeros(cells.shape[1], dtype=np.int64)
            last = 0
            for size in grid:
                pooled += cells[np.sort(indices[last:size])].sum(axis=0)
                write_counts(stream, pooled)
                last = size
    write_table(folder / "controls.tsv", ("draw", "cells"),
                ((i, size) for i in range(1, 201) for size in grid))


def subsample_targets(data, targets, scores, sizes, folder):
    counts = np.array([sizes[target] for target in scores])
    cutoff = np.median(counts)
    size = int(np.median(counts[counts < cutoff]))
    high = [target for target in scores if sizes[target] >= cutoff]
    mask = np.isin(targets, high)
    cells = read_cells(data, mask)
    selected = targets[mask]
    rng = np.random.default_rng(20261117)
    with (folder / "subsample.i32").open("wb") as stream:
        for target in high:
            pool = cells[selected == target]
            if len(pool) != sizes[target]:
                raise ValueError(f"Raw cell count differs for {target}")
            for _ in range(20):
                indices = rng.choice(len(pool), size, replace=False)
                write_counts(stream, pool[indices].sum(axis=0))
    write_table(folder / "subsample.tsv", ("target_id", "draw", "cells"),
                ((target, i, size) for target in high for i in range(1, 21)))


def resample(raw, results, destination):
    if destination.exists():
        raise FileExistsError(destination)
    sizes = {s: eligible_sizes(results, s) for s in ("K562", "RPE1")}
    shared = sizes["K562"].keys() & sizes["RPE1"].keys()
    with (results / "conservation" / "scores_0.5.tsv").open() as stream:
        scores = [r["target_id"] for r in csv.DictReader(stream, delimiter="\t")]
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "draws"
        for screen, filename in (("K562", "K562_essential_raw_singlecell_01.h5ad"),
                                 ("RPE1", "rpe1_raw_singlecell_01.h5ad")):
            folder = stage / screen
            folder.mkdir(parents=True)
            with h5py.File(raw / filename) as data:
                targets = labels(data["obs"], "gene_id")
                with (results / "conservation" / f"{screen}_targets.tsv").open() as stream:
                    totals = [sum(int(row[f"cells_rep{i}"]) for i in (1, 2, 3))
                              for row in csv.DictReader(stream, delimiter="\t")]
                median_target = int(np.median(totals))
                write_table(folder / "genes.tsv", ("gene_id",), ((g,) for g in data["var/gene_id"].asstr()[:]))
                sample_controls(read_cells(data, targets == "non-targeting"),
                                [sizes[screen][i] for i in shared], median_target, folder)
                if screen == "K562":
                    subsample_targets(data, targets, scores, sizes[screen], folder)
        stage.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("raw", "results", "destination"):
        parser.add_argument(name, type=Path)
    resample(**vars(parser.parse_args()))
