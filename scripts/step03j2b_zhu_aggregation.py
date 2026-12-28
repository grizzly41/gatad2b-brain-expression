from pathlib import Path
from datetime import datetime, timezone
import argparse
import json
import itertools

import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

from step03j2a_zhu_replay import (
    PANEL,
    sha256,
    require,
    normalize_integer,
    read_table,
)

PINS = {
    "replay": (
        "results/step03j2a/20261227T131708630110Z/"
        "matched_cell_counts_replay.tsv.gz",
        "ed2b6d08eeac2f31487736619df91972c"
        "eb80f1cd0fffe2b805c2d06dc2b8240",
    ),
    "h5ad": (
        "data/raw/cellxgene/zhu2023_6de7295c.h5ad",
        "f6c0b8925be85b337966ae475f6e1a82"
        "dcd06fbf55133c0b458b45ea4410fb1f",
    ),
    "fine": (
        "results/step03h6a/20261227T105819871152Z/"
        "donor_celltype_panel.tsv",
        "bc58402d0a558eaeae60286e65c3107833"
        "cc22870c7812e15679637a9ce1e759",
    ),
    "broad": (
        "results/step03h6b/20261227T110059238067Z/"
        "donor_broad_celltype_panel.tsv",
        "2ece54c64793990afd01cefa1f082f2f"
        "2c23e21fcdf7fdb5364aef6bd407ea5c",
    ),
    "contrasts": (
        "results/step03h6b/20261227T110059238067Z/"
        "descriptive_contrasts.tsv",
        "3f6417089e444c4c8420a9648b542afb"
        "acec884af803c47df0cc5a3f687681b2",
    ),
    "main": (
        "results/step03h6b/20261227T110059238067Z/"
        "gatad2b_main_contrasts.tsv",
        "708f1e7ac43235ee82e245e095955987"
        "0eb406786ae703d00d5b0e07cd7f2ff1",
    ),
}

ENSEMBL = dict(zip(PANEL, [
    "ENSG00000143614",
    "ENSG00000167491",
    "ENSG00000170004",
    "ENSG00000111642",
    "ENSG00000134046",
    "ENSG00000071655",
    "ENSG00000116478",
    "ENSG00000196591",
    "ENSG00000182979",
    "ENSG00000149480",
    "ENSG00000057935",
    "ENSG00000162521",
    "ENSG00000102054",
], strict=True))

STAGES = {
    "EaFet1": "early_fetal",
    "EaFet2": "early_fetal",
    "LaFet1": "late_fetal",
    "LaFet2": "late_fetal",
    "Inf1": "infant",
    "Inf2": "infant",
    "Child1": "child",
    "Child2": "child",
    "Adol1": "adolescent",
    "Adol2": "adolescent",
    "Adult1": "adult",
    "Adult2": "adult",
}

BROAD = {
    "EN_combined": {
        "EN", "EN-fetal-early", "EN-fetal-late"
    },
    "IN_combined": {
        "IN-CGE", "IN-MGE", "IN-fetal"
    },
}

METRICS = [
    "distributed_pooled_cpm",
    "positive_fraction",
    "mean_log1p_count",
]

INTEGER_FIELDS = [
    "nuclei",
    "distributed_count_sum",
    "distributed_library_sum",
    "positive_nuclei",
]

FLOAT_FIELDS = [
    "positive_fraction",
    "mean_distributed_count",
    "mean_log1p_count",
    "distributed_pooled_cpm",
]

CONTRASTS = {
    "prenatal_vs_postnatal": (
        {"early_fetal", "late_fetal"},
        {"infant", "child", "adolescent", "adult"},
    ),
    "early_fetal_vs_late_fetal": (
        {"early_fetal"}, {"late_fetal"}
    ),
    "early_fetal_vs_infant": (
        {"early_fetal"}, {"infant"}
    ),
    "early_fetal_vs_adult": (
        {"early_fetal"}, {"adult"}
    ),
    "late_fetal_vs_adult": (
        {"late_fetal"}, {"adult"}
    ),
    "infant_vs_adult": (
        {"infant"}, {"adult"}
    ),
}


def audit_h5ad(path, cells):
    a = ad.read_h5ad(path)

    require(a.shape == (45549, 29382), "H5AD shape")
    require(a.raw is not None, "Missing raw/X")
    require(a.obs_names.is_unique, "Duplicate obs IDs")
    require(a.var_names.is_unique, "Duplicate X gene IDs")
    require(a.raw.var_names.is_unique, "Duplicate raw gene IDs")

    x = a.X
    raw = a.raw.X

    require(sparse.isspmatrix_csr(x), "X is not CSR")
    require(sparse.isspmatrix_csr(raw), "raw/X is not CSR")

    require(x.has_canonical_format, "Noncanonical X")
    require(raw.has_canonical_format, "Noncanonical raw/X")

    require(
        a.var_names.equals(a.raw.var_names),
        "X/raw gene order mismatch",
    )
    require(
        np.array_equal(x.indptr, raw.indptr),
        "Sparse pointer mismatch",
    )
    require(
        np.array_equal(x.indices, raw.indices),
        "Sparse support mismatch",
    )

    total_entries = raw.nnz
    require(total_entries == 85516976, "Unexpected nnz")

    max_error = 0.0
    block = 5000000

    for start in range(0, total_entries, block):
        end = min(start + block, total_entries)

        rr = raw.data[start:end].astype(np.float64)
        xx = x.data[start:end].astype(np.float64)

        require(np.isfinite(rr).all(), "Nonfinite raw count")
        require(np.isfinite(xx).all(), "Nonfinite X")
        require((rr > 0).all(), "Nonpositive stored count")
        require((rr == np.floor(rr)).all(), "Noninteger raw")

        err = float(np.max(np.abs(xx - np.log1p(rr))))
        max_error = max(max_error, err)

        require(err <= 5e-7, "LOG1P mismatch")

        print("LOG1P SCAN:", end, "/", total_entries, flush=True)

    raw_total = int(raw.sum(dtype=np.float64))

    require(raw_total == 175114070, "raw/X total mismatch")

    require(
        set(a.obs_names.astype(str)) == set(cells["Cell_ID"]),
        "Cell identity mismatch",
    )

    geo = cells.set_index("Cell_ID").loc[
        a.obs_names.astype(str)
    ]

    for gene in PANEL:
        ensembl = ENSEMBL[gene]

        require(ensembl in a.raw.var_names, "Missing " + gene)

        pos = a.raw.var_names.get_loc(ensembl)

        require(
            str(a.raw.var.iloc[pos]["feature_name"]) == gene,
            "Symbol mismatch: " + gene,
        )
        require(
            str(a.var.iloc[pos]["feature_name"]) == gene,
            "X symbol mismatch: " + gene,
        )

        observed = raw[:, pos].toarray().ravel()
        expected = geo[gene].to_numpy(dtype=np.int64)

        require(
            np.array_equal(observed, expected),
            "GEO/raw count mismatch: " + gene,
        )

        print(gene, "EXACT PASS", int(expected.sum()))

    return {
        "checked_entries": total_entries,
        "max_log1p_error": max_error,
        "raw_total": raw_total,
        "all_panel_exact": True,
    }


def aggregate_group(frame, donor, label):
    n = len(frame)

    require(n > 0, "Empty donor group")

    library = int(frame["total_umi"].sum())

    require(library > 0, "Zero library sum")

    output = []

    for gene in PANEL:
        values = frame[gene].to_numpy(dtype=np.int64)

        total = int(values.sum())
        positive = int((values > 0).sum())

        output.append({
            "donor_id": donor,
            "stage": STAGES[donor],
            "cell_type": label,
            "gene": gene,
            "nuclei": n,
            "distributed_count_sum": total,
            "distributed_library_sum": library,
            "positive_nuclei": positive,
            "positive_fraction": positive / n,
            "mean_distributed_count": total / n,
            "mean_log1p_count": float(
                np.log1p(values.astype(np.float64)).mean()
            ),
            "distributed_pooled_cpm": 1e6 * total / library,
        })

    return output


def aggregate(cells):
    fine = []
    broad = []

    for donor, block in cells.groupby("donor_id"):
        fine.extend(aggregate_group(block, donor, "ALL"))

        for label, group in block.groupby("cell_type"):
            fine.extend(aggregate_group(group, donor, label))

        for label, members in BROAD.items():
            group = block[block["cell_type"].isin(members)]

            if not group.empty:
                broad.extend(aggregate_group(group, donor, label))

    return pd.DataFrame(fine), pd.DataFrame(broad)


def compare_aggregation(observed, reference_path):
    reference = pd.read_csv(reference_path, sep="\t")

    print("REFERENCE HEADER:", list(reference.columns))

    if "cell_type" not in reference.columns:
        candidates = [
            c for c in [
                "cell_group",
                "group",
                "broad_group",
                "broad_cell_type",
                "celltype",
            ]
            if c in reference.columns
        ]

        require(
            len(candidates) == 1,
            "Cannot identify reference cell type column",
        )

        reference = reference.rename(
            columns={candidates[0]: "cell_type"}
        )

    keys = ["donor_id", "stage", "cell_type", "gene"]

    x = observed.set_index(keys, verify_integrity=True).sort_index()
    y = reference.set_index(keys, verify_integrity=True).sort_index()

    pd.testing.assert_index_equal(x.index, y.index)

    for field in INTEGER_FIELDS:
        require(
            np.array_equal(x[field].to_numpy(), y[field].to_numpy()),
            "Integer aggregate mismatch: " + field,
        )

    for field in FLOAT_FIELDS:
        np.testing.assert_allclose(
            x[field].to_numpy(dtype=float),
            y[field].to_numpy(dtype=float),
            rtol=1e-9,
            atol=5e-8,
            err_msg=field,
        )

    print("AGGREGATE REPLAY PASS:", len(x))


def deletion_range(a, b):
    effects = []

    for i, j in itertools.product(
        [None, *range(len(a))],
        [None, *range(len(b))],
    ):
        if i is None and j is None:
            continue

        aa = a if i is None else np.delete(a, i)
        bb = b if j is None else np.delete(b, j)

        effects.append(float(bb.mean() - aa.mean()))

    return min(effects), max(effects)


def contrasts(table):
    result = []

    for (group, gene), rows in table.groupby(
        ["cell_type", "gene"]
    ):
        for threshold in [10, 30, 50, 100]:
            eligible = rows[rows["nuclei"] >= threshold]

            for name, (stages_a, stages_b) in CONTRASTS.items():
                left = eligible[eligible["stage"].isin(stages_a)]
                right = eligible[eligible["stage"].isin(stages_b)]

                if len(left) < 2 or len(right) < 2:
                    continue

                require(
                    left["donor_id"].is_unique,
                    "Duplicate left donor",
                )
                require(
                    right["donor_id"].is_unique,
                    "Duplicate right donor",
                )
                require(
                    not (
                        set(left["donor_id"])
                        & set(right["donor_id"])
                    ),
                    "Overlapping contrast donors",
                )

                for metric in METRICS:
                    a = left[metric].to_numpy(dtype=float)
                    b = right[metric].to_numpy(dtype=float)

                    mean_a = float(a.mean())
                    mean_b = float(b.mean())
                    delta = mean_b - mean_a

                    lo, hi = deletion_range(a, b)

                    stable = (
                        (delta < 0 and hi < 0)
                        or (delta > 0 and lo > 0)
                    )

                    result.append({
                        "cell_type": group,
                        "gene": gene,
                        "contrast": name,
                        "min_nuclei": threshold,
                        "metric": metric,
                        "n_a": len(a),
                        "n_b": len(b),
                        "mean_a": mean_a,
                        "mean_b": mean_b,
                        "delta": delta,
                        "ratio": (
                            mean_b / mean_a
                            if mean_a > 0 else np.nan
                        ),
                        "deletion_min": lo,
                        "deletion_max": hi,
                        "deletion_stable": stable,
                    })

    return pd.DataFrame(result)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    paths = {}
    hashes = {}

    print("=== SOURCE PINS ===")

    for name, (relative, expected) in PINS.items():
        path = root / relative
        observed = sha256(path)

        require(observed == expected, "Pin mismatch: " + name)

        paths[name] = path
        hashes[relative] = observed

        print(name, "PASS")

    cells = normalize_integer(
        read_table(paths["replay"]),
        ["total_umi", *PANEL],
    )

    require(len(cells) == 45549, "Cell count")
    require(cells["Cell_ID"].is_unique, "Duplicate cell IDs")
    require(set(cells["donor_id"]) == set(STAGES), "Donor set")
    require(cells["cell_type"].nunique() == 15, "Cell type count")

    print("=== FULL CELLXGENE MATRIX AUDIT ===")

    matrix_audit = audit_h5ad(paths["h5ad"], cells)
    print(json.dumps(matrix_audit, indent=2))

    print("=== DONOR AGGREGATION REPLAY ===")

    fine, broad = aggregate(cells)

    require(len(fine) == 2106, "Fine aggregate row count")
    require(len(broad) == 312, "Broad aggregate row count")

    compare_aggregation(fine, paths["fine"])
    compare_aggregation(broad, paths["broad"])

    print("=== DESCRIPTIVE CONTRAST REPLAY ===")

    table = pd.concat([fine, broad], ignore_index=True)
    effects = contrasts(table)

    print("Recomputed contrast rows:", len(effects))
    require(len(effects) == 2730, "Contrast inventory mismatch")

    primary = effects[
        (effects["gene"] == "GATAD2B")
        & (effects["min_nuclei"] == 50)
        & (effects["metric"] == "distributed_pooled_cpm")
        & (effects["contrast"] == "prenatal_vs_postnatal")
        & effects["cell_type"].isin([
            "ALL", "EN_combined", "IN_combined"
        ])
    ].set_index("cell_type")

    expected = {
        "ALL": (4, 8, -18.445462, False),
        "EN_combined": (4, 6, -5.116057, False),
        "IN_combined": (4, 7, -69.582257, True),
    }

    for group, (na, nb, delta, stable) in expected.items():
        row = primary.loc[group]

        require(int(row["n_a"]) == na, "Left donor count")
        require(int(row["n_b"]) == nb, "Right donor count")
        require(abs(row["delta"] - delta) < 1e-5, "Delta")
        require(bool(row["deletion_stable"]) == stable, "Stability")

    print(primary.to_string())

    print("=== GATAD2B THRESHOLD SENSITIVITY ===")

    sensitivity = effects[
        (effects["gene"] == "GATAD2B")
        & (effects["contrast"] == "prenatal_vs_postnatal")
        & effects["cell_type"].isin([
            "ALL", "EN_combined", "IN_combined"
        ])
    ]

    print(sensitivity[
        [
            "cell_type", "metric", "min_nuclei",
            "n_a", "n_b", "delta",
            "deletion_min", "deletion_max",
            "deletion_stable",
        ]
    ].to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step03j2b" / stamp
    out.mkdir(parents=True, exist_ok=False)

    files = {
        "donor_celltype_panel_replay.tsv": fine,
        "donor_broad_panel_replay.tsv": broad,
        "descriptive_contrasts_replay.tsv": effects,
        "gatad2b_sensitivity_replay.tsv": sensitivity,
    }

    for name, frame in files.items():
        frame.to_csv(
            out / name,
            sep="\t",
            index=False,
            mode="x",
        )

    print("=== FROZEN CONTRAST SCHEMA ===")

    for label in ["contrasts", "main"]:
        reference = pd.read_csv(paths[label], sep="\t")

        print(label, "rows:", len(reference))
        print("Columns:", list(reference.columns))
        print(reference.head(2).to_string(index=False))

    summary = {
        "status": "STEP03J2B_AGGREGATION_REPLAY_PASS",
        "matrix_audit": matrix_audit,
        "fine_rows": len(fine),
        "broad_rows": len(broad),
        "contrast_rows": len(effects),
        "frozen_aggregation_reconciled": True,
        "primary_contrasts_reconciled": 3,
        "full_frozen_contrast_reconciliation": "PENDING",
        "statistical_inference": "NOT_PERFORMED",
        "inputs": hashes,
        "script_sha256": sha256(Path(__file__)),
        "outputs": {
            name: sha256(out / name) for name in files
        },
    }

    with (out / "summary.json").open("x") as handle:
        json.dump(summary, handle, indent=2)

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print(summary["status"])


if __name__ == "__main__":
    main()
