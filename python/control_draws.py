"""Draw pseudo-perturbations from non-targeting cells."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from pseudobulk import labels


def draw_controls(source, bulk, destination):
    with (bulk / "samples.tsv").open() as stream:
        samples = list(csv.DictReader(stream, delimiter="\t"))
    with (bulk / "genes.tsv").open() as stream:
        genes = [r["gene_id"] for r in csv.DictReader(stream, delimiter="\t")]
    sizes = {}
    for sample in samples:
        target = sample["target_id"]
        if target != "non-targeting":
            sizes[target] = sizes.get(target, 0) + int(sample["cells"])
    draw_size = int(np.median(list(sizes.values())))
    counts = np.memmap(bulk / "counts.i32", "<i4", "r", shape=(len(samples), len(genes)))
    with h5py.File(source) as data:
        np.testing.assert_array_equal(genes, data["var/gene_id"].asstr()[:])
        control = labels(data["obs"], "gene_id") == "non-targeting"
        _, batch = np.unique(data["obs/gem_group"][:], return_inverse=True)
        reps = batch[control] % 3
        matrix = data["X"]
        cells = np.empty((sum(control), len(genes)), dtype=np.int32)
        offset = 0
        for start in range(0, len(control), 1024):
            mask = control[start:start + 1024]
            if mask.any():
                block = matrix[start:start + len(mask)][mask]
                if not np.all((block >= 0) & (block <= np.iinfo(np.int32).max) & (block == np.floor(block))):
                    raise ValueError("Invalid raw counts")
                cells[offset:offset + len(block)] = block
                offset += len(block)
    for i, s in enumerate(samples):
        if s["target_id"] == "non-targeting":
            mask = reps == int(s["replicate"]) - 1
            np.testing.assert_equal(mask.sum(), int(s["cells"]))
            np.testing.assert_array_equal(cells[mask].sum(axis=0), counts[i])

    rng = np.random.default_rng(20261117)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise FileExistsError(destination)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        path = Path(tmp) / "draws.i32"
        with path.open("wb") as stream:
            for _ in range(200):
                selected = rng.choice(len(cells), draw_size, replace=False)
                for rep in range(3):
                    group = selected[reps[selected] == rep]
                    if len(group) == 0:
                        raise ValueError("Empty pseudo-perturbation replicate")
                    total = cells[group].sum(axis=0)
                    if total.max() > np.iinfo(np.int32).max:
                        raise OverflowError("Control count exceeds int32")
                    total.astype("<i4").tofile(stream)
        path.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "bulk", "destination"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    draw_controls(args.source, args.bulk, args.destination)
