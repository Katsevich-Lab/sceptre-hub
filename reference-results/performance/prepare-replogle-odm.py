"""Copy the frozen Replogle response rows to a verified native ODM."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_root", type=Path)
    parser.add_argument("out", type=Path, help="new directory on Betty")
    args = parser.parse_args()
    root = args.data_root
    out = args.out
    out.mkdir()
    panel = root / "wilcoxon-cpu-opt-20261023-0ffb/paired-v2"
    family_path = panel / "FAMILY-FREEZE.json"
    family = json.loads(family_path.read_text())
    rows = family["pilot"]["source_gene_indices"]
    source = root / "data/external/replogle-2022/processed/rd7/gene.odm"
    destination = out / "selected-response.odm"
    row_receipts = []
    with (
        h5py.File(source, "r") as raw,
        h5py.File(panel / "gene-native-view.h5", "r") as reference,
        h5py.File(destination, "x") as selected,
    ):
        archive = reference["counts"]
        source_ptr = raw["ptr"][:]
        archived_ptr = archive["indptr"][:]
        source_ids = raw["feature_ids"][:]
        cell_count = int(raw["dimension"][1])
        if len(rows) != 64 or cell_count != 616184 or len(set(rows)) != 64:
            raise ValueError("unexpected October response panel")
        if not np.array_equal(source_ids, archive["barcodes"][:]):
            raise ValueError("archived gene IDs differ from the raw ODM")
        lens = [int(source_ptr[i + 1]) - int(source_ptr[i]) for i in rows]
        ptr = np.r_[0, np.cumsum(lens)]
        selected["dimension"] = np.array([len(rows), cell_count], dtype=raw["dimension"].dtype)
        selected["integer_id"] = raw["integer_id"][:]
        selected.create_dataset("feature_ids", data=source_ids[rows], dtype=raw["feature_ids"].dtype)
        selected.create_dataset("ptr", data=ptr, dtype=raw["ptr"].dtype)
        for name in ("j", "x"):
            selected.create_dataset(name, shape=(int(ptr[-1]),), dtype=raw[name].dtype, chunks=True)
        for row, original in enumerate(rows):
            original_span = slice(*map(int, source_ptr[original:original + 2]))
            archived_span = slice(*map(int, archived_ptr[original:original + 2]))
            selected_span = slice(*map(int, ptr[row:row + 2]))
            checksums = {}
            for name, match in (("j", "indices"), ("x", "data")):
                values = raw[name][original_span]
                if not np.array_equal(values, archive[match][archived_span]):
                    raise ValueError(f"archived counts differ for row {original}, field {name}")
                selected[name][selected_span] = values
                if not np.array_equal(values, selected[name][selected_span]):
                    raise ValueError(f"ODM write-back differs for row {original}, field {name}")
                checksums[name] = hashlib.sha256(values.tobytes()).hexdigest()
            row_receipts.append({"source_row_zero_based": int(original), "checksums": checksums})
    digest = hashlib.sha256(destination.read_bytes()).hexdigest()
    receipt = {
        "path": str(destination.relative_to(root)), "sha256": digest,
        "source": str(source), "family_sha256": hashlib.sha256(family_path.read_bytes()).hexdigest(),
        "rows": row_receipts,
    }
    (out / "identity.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
