from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import gzip
import json
import subprocess
import sys

import numpy as np
import pandas as pd
import anndata as ad


PANEL = [
    "GATAD2B", "GATAD2A",
    "CHD3", "CHD4",
    "MBD2", "MBD3",
    "HDAC1", "HDAC2",
    "MTA1", "MTA2", "MTA3",
    "RBBP4", "RBBP7",
]

NUMERIC = ["total_umi", *PANEL]

PREFIX = {
    "4": "LaFet1",
    "8": "LaFet2",
    "11": "EaFet2",
    "16": "EaFet1",
    "4413": "Inf1",
    "4422": "Inf2",
    "5936": "Adol2",
    "5977": "Child2",
    "6007": "Adol1",
    "6032": "Child1",
    "150656": "Adult2",
    "150666": "Adult1",
}

META_COLUMNS = {
    "Barcode": "barcode",
    "Donor ID": "donor_id",
    "Cell type": "cell_type",
    "UMI counts": "metadata_umi",
    "gene count": "metadata_gene_count",
    "raw reads count": "metadata_raw_reads",
    "mapped reads count": "metadata_mapped_reads",
}

META_NUMERIC = [
    "metadata_umi",
    "metadata_gene_count",
    "metadata_raw_reads",
    "metadata_mapped_reads",
]

SOURCES = {
    "geo_outer": (
        "data/raw/geo/GSE204683/"
        "GSE204683_count_matrix.RDS.gz",
        "48b313be5330fce66a68c5f76a655e4fc"
        "71505048d9010fd2bd8ce519bd67d13",
    ),
    "geo_inner": (
        "data/derived/geo/GSE204683/count_matrix.inner.RDS",
        "9f91ba0d22bf2795a24a881f4b09fdecaf"
        "753652d4fa99b6d4bc1fb2c6b32b7f",
    ),
    "geo_metadata": (
        "data/raw/geo/GSE204683/GSE204683_barcodes.tsv.gz",
        "544f3ed421afabf1d16689623033ead671"
        "11cebf525ac8f8e8f084f5f8a1cdde",
    ),
    "frozen_counts": (
        "results/step03h3/20261226T180119Z/cell_counts.tsv.gz",
        "7026bd935e790c9e394621b2d7f8166fe"
        "21ad7740ca0229001302ca070f1651d",
    ),
    "frozen_matched": (
        "results/step03h4r1/20261227T103413853309Z/"
        "matched_cell_counts.tsv.gz",
        "c1c029c4560d064aed1e51b66f9027951"
        "cf69e8e29087afb2301004f1dac970f",
    ),
    "cellxgene": (
        "data/raw/cellxgene/zhu2023_6de7295c.h5ad",
        "f6c0b8925be85b337966ae475f6e1a82"
        "dcd06fbf55133c0b458b45ea4410fb1f",
    ),
    "freeze": (
        "results/step03h7/20261227T110402387470Z/"
        "freeze_manifest.json",
        "034d20c7e530af4a94c79cbc0919bc40"
        "b8e9403140dbb63e60b9e289815ff9f2",
    ),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def hash_stream(stream):
    digest = hashlib.sha256()
    while True:
        block = stream.read(8 * 1024 * 1024)
        if not block:
            break
        digest.update(block)
    return digest.hexdigest()


def sha256(path):
    with open(path, "rb") as stream:
        return hash_stream(stream)


def read_table(path):
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )


def normalize_integer(frame, columns):
    frame = frame.copy()

    for column in columns:
        values = pd.to_numeric(
            frame[column], errors="raise"
        ).to_numpy(dtype=np.float64)

        require(
            np.isfinite(values).all(),
            f"{column}: nonfinite values",
        )
        require(
            (values >= 0).all(),
            f"{column}: negative values",
        )
        require(
            (values == np.floor(values)).all(),
            f"{column}: noninteger values",
        )
        require(
            (values < 2**53).all(),
            f"{column}: integer conversion out of range",
        )

        frame[column] = values.astype(np.int64)

    return frame


def compare_exact(a, b, keys, columns):
    require(
        not a.duplicated(keys).any(),
        "Duplicate keys in replay",
    )
    require(
        not b.duplicated(keys).any(),
        "Duplicate keys in reference",
    )

    x = a.set_index(keys)[columns].sort_index()
    y = b.set_index(keys)[columns].sort_index()

    pd.testing.assert_frame_equal(
        x, y,
        check_exact=True,
        check_dtype=False,
    )


def reconcile(counts, metadata):
    counts = normalize_integer(counts, NUMERIC)

    require(
        not counts["Cell_ID"].duplicated().any(),
        "Duplicate expression IDs",
    )

    parsed = counts["Cell_ID"].str.extract(
        r"^([0-9]+)_([ACGT]+-[0-9]+)$"
    )

    require(
        not parsed.isna().any().any(),
        "Unexpected expression ID format",
    )

    counts["source_prefix"] = parsed[0]
    counts["barcode"] = parsed[1]
    counts["donor_id"] = parsed[0].map(PREFIX)

    require(
        not counts["donor_id"].isna().any(),
        "Unknown source prefix",
    )

    metadata = metadata.rename(columns=META_COLUMNS)
    metadata = normalize_integer(metadata, META_NUMERIC)

    keys = ["donor_id", "barcode"]

    require(
        not metadata.duplicated(keys).any(),
        "Duplicate donor-barcode metadata keys",
    )
    require(
        not counts.duplicated(keys).any(),
        "Duplicate donor-barcode expression keys",
    )

    require(
        set(map(tuple, counts[keys].to_numpy()))
        == set(map(tuple, metadata[keys].to_numpy())),
        "Incomplete donor-barcode bijection",
    )

    matched = counts.merge(
        metadata,
        on=keys,
        how="inner",
        validate="one_to_one",
    )

    require(
        len(matched) == len(counts) == len(metadata),
        "Join row count mismatch",
    )

    return matched


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--r-env", default="singlecell")
    parser.add_argument("--rscript", default=None)
    args = parser.parse_args()

    root = args.root.resolve()

    print("=== INPUT SOURCE PINS ===", flush=True)

    paths = {}
    source_hashes = {}

    for name, (relative, expected) in SOURCES.items():
        path = root / relative

        require(path.is_file(), f"Missing {path}")

        observed = sha256(path)

        require(
            observed == expected,
            f"SHA256 mismatch: {path}: {observed}",
        )

        paths[name] = path
        source_hashes[relative] = observed
        print(name, "PASS", flush=True)

    print("=== NESTED GZIP PROVENANCE ===", flush=True)

    with gzip.open(paths["geo_outer"], "rb") as stream:
        inner_hash = hash_stream(stream)

    require(
        inner_hash == SOURCES["geo_inner"][1],
        "Derived RDS does not match decompressed GEO archive",
    )

    print("OUTER TO INNER RDS REPLAY PASS", flush=True)

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step03j2a" / stamp
    out.mkdir(parents=True, exist_ok=False)

    replay_path = out / "cell_counts_replay.tsv"
    r_script = root / "scripts/step03j2a_zhu_extract.R"

    if args.rscript:
        command = [args.rscript]
    else:
        command = [
            "conda", "run",
            "--no-capture-output",
            "-n", args.r_env,
            "Rscript",
        ]

    subprocess.run(
        command + [
            str(r_script),
            str(paths["geo_inner"]),
            str(replay_path),
        ],
        check=True,
    )

    print("=== FROZEN EXPRESSION REPLAY ===", flush=True)

    counts = normalize_integer(
        read_table(replay_path), NUMERIC
    )
    frozen = normalize_integer(
        read_table(paths["frozen_counts"]), NUMERIC
    )

    require(len(counts) == 45549, "Wrong nucleus count")

    compare_exact(
        counts, frozen,
        ["Cell_ID"], NUMERIC,
    )

    require(
        counts["total_umi"].sum() == 175761621,
        "Library sum mismatch",
    )
    require(
        counts["GATAD2B"].sum() == 30748,
        "GATAD2B sum mismatch",
    )

    print("ALL NUCLEI AND 13 GENES EXACT PASS")

    print("=== GEO ANNOTATION RECONCILIATION ===")

    metadata = read_table(paths["geo_metadata"])
    matched = reconcile(counts, metadata)

    frozen_matched = normalize_integer(
        read_table(paths["frozen_matched"]),
        NUMERIC + META_NUMERIC,
    )

    compare_exact(
        matched,
        frozen_matched,
        ["Cell_ID"],
        NUMERIC + META_NUMERIC + [
            "source_prefix",
            "donor_id",
            "barcode",
            "cell_type",
        ],
    )

    require(
        matched["donor_id"].nunique() == 12,
        "Donor count mismatch",
    )

    print("GEO METADATA EXACT REPLAY PASS")

    print("=== CELLXGENE INDEPENDENT ID CHECK ===")

    a = ad.read_h5ad(paths["cellxgene"], backed="r")

    try:
        obs = a.obs[
            ["donor_id", "author_cell_type"]
        ].copy()

        obs.index = obs.index.astype(str)
        obs.index.name = "Cell_ID"
        obs = obs.reset_index()

        obs = obs.rename(
            columns={"author_cell_type": "cell_type"}
        )

        for column in ["donor_id", "cell_type"]:
            obs[column] = obs[column].astype(str)

        compare_exact(
            matched,
            obs,
            ["Cell_ID"],
            ["donor_id", "cell_type"],
        )
    finally:
        a.file.close()

    print("CELLXGENE ID, DONOR AND CELL TYPE EXACT PASS")

    matched_path = out / "matched_cell_counts_replay.tsv.gz"

    matched.to_csv(
        matched_path,
        sep="\t",
        index=False,
        compression="gzip",
        mode="x",
    )

    summary = {
        "status": "STEP03J2A_GEO_REPLAY_PASS",
        "nuclei": int(len(matched)),
        "donors": int(matched["donor_id"].nunique()),
        "genes": len(PANEL),
        "total_distributed_counts": int(
            matched["total_umi"].sum()
        ),
        "gatad2b_positive_nuclei": int(
            (matched["GATAD2B"] > 0).sum()
        ),
        "gatad2b_count_sum": int(
            matched["GATAD2B"].sum()
        ),
        "exact_frozen_expression_replay": True,
        "exact_frozen_metadata_replay": True,
        "exact_cellxgene_annotation_reconciliation": True,
        "count_semantics": (
            "Distributed integer expression counts; "
            "uncorrected UMI not established"
        ),
        "python": sys.version,
        "inputs": source_hashes,
        "scripts": {
            r_script.name: sha256(r_script),
            Path(__file__).name: sha256(Path(__file__)),
        },
        "outputs": {
            replay_path.name: sha256(replay_path),
            matched_path.name: sha256(matched_path),
        },
    }

    with (out / "summary.json").open("x") as stream:
        json.dump(
            summary,
            stream,
            indent=2,
            ensure_ascii=False,
        )

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print("STEP03J2A_GEO_REPLAY_PASS")


if __name__ == "__main__":
    main()
