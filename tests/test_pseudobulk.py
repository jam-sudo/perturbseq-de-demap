"""Exercise both command-line steps on a small essential-screen fixture."""

import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def run(script, *args):
    executable = sys.executable if script.endswith(".py") else "Rscript"
    return subprocess.run([executable, script, *args], cwd=ROOT, check=True,
                          env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_pipeline():
    rng = np.random.default_rng(12)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        source, bulk, result = (tmp / name for name in ("cells.h5ad", "bulk", "result"))
        names = ["non-targeting", "strong", "weak", "rare", "unmeasured", "silent"]
        gene_ids = ["strong", "weak", "rare"] + [f"g{i}" for i in range(96)] + ["silent"]
        batches = [10, 2, 9, 7]
        expected = {}
        matrix, groups, targets = [], [], []
        for batch in batches:
            rep = sorted(batches).index(batch) % 3 + 1
            for i, name in enumerate(names):
                cells = 0 if name == "rare" and rep == 2 else 10
                block = rng.poisson(10, size=(cells, len(gene_ids)))
                block[:, -1] = 0
                if name in ("strong", "unmeasured"):
                    if name == "strong":
                        block[:, 0] = 0
                    block[:, 5:10] *= 5
                if cells:
                    key = (name, rep)
                    expected[key] = expected.get(key, 0) + block.sum(axis=0)
                matrix.extend(block)
                groups.extend([batch] * cells)
                targets.extend([i] * cells)
        with h5py.File(source, "w") as f:
            f["obs/gem_group"] = groups
            for field in ("gene", "gene_id"):
                categories = names if field == "gene" else [*names[:-2], "nan"]
                f["obs/__categories/" + field] = np.array(categories, dtype="S")
                f["obs/" + field] = targets if field == "gene" else np.minimum(targets, len(categories) - 1)
            f["var/gene_id"] = np.array(gene_ids, dtype="S")
            f["var/__categories/gene_name"] = np.array(gene_ids, dtype="S")
            f["var/gene_name"] = np.arange(len(gene_ids))
            f["X"] = np.array(matrix, dtype="f4")
        run("python/pseudobulk.py", source, bulk)
        samples = rows(bulk / "samples.tsv")
        counts = np.fromfile(bulk / "counts.i32", dtype="<i4").reshape(len(samples), len(gene_ids))
        keys = [(s["target_id"], int(s["replicate"])) for s in samples]
        assert set(keys) == set(expected)
        for key, total in zip(keys, counts):
            np.testing.assert_array_equal(total, expected[key])
        run("R/pseudobulk_de.R", bulk, result)
        qc = {s["target_id"]: s for s in rows(result / "targets.tsv")}
        assert {k for k, v in qc.items() if v["included"] == "TRUE"} == {"strong", "unmeasured", "silent"}
        assert qc["rare"]["cells_rep2"] == "0" and qc["rare"]["de_genes"] == "NA"
        assert qc["strong"]["knockdown"] == "1"
        assert qc["unmeasured"]["low_expression"] == "TRUE"
        assert qc["silent"]["low_expression"] == "TRUE" and qc["silent"]["knockdown"] == "NA"
        run("tests/check_de.R", bulk, result)

        with h5py.File(source, "r+") as f:
            f["obs/gem_group"][:] = 1
            del f["X"]
        failure = subprocess.run([sys.executable, ROOT / "python/pseudobulk.py", source, tmp / "bad"],
                                 capture_output=True, text=True)
        assert failure.returncode and "Three or more" in failure.stderr and not (tmp / "bad").exists()


if __name__ == "__main__":
    test_pipeline()
