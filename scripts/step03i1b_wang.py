import hashlib
import json
import os
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
from anndata.io import read_elem

ROOT = Path(__file__).resolve().parents[1]

VERSION = "a4310202-4dc8-4e1b-a96d-d9675f5b14d1"
SIZE = 2782116565
N = 232328
G = 35477

META = (
    ROOT / "data/raw/cellxgene/"
    "wang2025_collection.json"
)

H5AD = (
    ROOT / "data/raw/cellxgene/"
    "wang2025_a4310202.h5ad"
)

META_SHA256 = (
    "3dca61acc124b90a9f6f0844426e7504843413794b8ffe14015daf048c851e2f"
)

PANEL = [
    "GATAD2B", "GATAD2A",
    "CHD3", "CHD4",
    "MBD2", "MBD3",
    "HDAC1", "HDAC2",
    "MTA1", "MTA2", "MTA3",
    "RBBP4", "RBBP7"
]

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(
            f, "sha256"
        ).hexdigest()


def inspect_matrix(f, path):

    if path not in f:
        return None

    obj = f[path]

    result = {
        "path": path,
        "encoding": str(
            obj.attrs.get("encoding-type", "")
        )
    }

    if isinstance(obj, h5py.Group):

        result["shape"] = [
            int(v) for v in obj.attrs.get("shape", [])
        ]

        for key in ("data", "indices", "indptr"):

            if key in obj:

                result[key] = {
                    "shape": list(obj[key].shape),
                    "dtype": str(obj[key].dtype)
                }

    else:

        result["shape"] = list(obj.shape)
        result["dtype"] = str(obj.dtype)

    print(json.dumps(result, indent=2))

    return result


def main():

    print("=== SOURCE METADATA PIN ===")

    assert sha256(META) == META_SHA256

    collection = json.loads(META.read_text())

    assert collection["doi"] == (
        "10.1038/s41586-024-08351-7"
    )

    datasets = [
        d for d in collection["datasets"]
        if d["dataset_version_id"] == VERSION
    ]

    assert len(datasets) == 1

    dataset = datasets[0]

    assert dataset["cell_count"] == N
    assert dataset["feature_count"] == G

    assets = [
        a for a in dataset["assets"]
        if a["filetype"] == "H5AD"
    ]

    assert len(assets) == 1

    asset = assets[0]

    assert asset["filesize"] == SIZE

    url = (
        "https://datasets.cellxgene.cziscience.com/"
        + VERSION + ".h5ad"
    )

    assert asset["url"] == url

    print("SOURCE METADATA PASS")

    print("\n=== H5AD ACQUISITION ===")

    part = H5AD.with_name(H5AD.name + ".part")

    if not H5AD.exists():

        free = shutil.disk_usage(H5AD.parent).free

        print("Free disk bytes:", free)

        assert free > 10*1024**3

        if part.exists():
            assert part.stat().st_size <= SIZE

        if (
            not part.exists()
            or part.stat().st_size < SIZE
        ):

            subprocess.run(
                [
                    "curl",
                    "--fail",
                    "--location",
                    "--retry", "3",
                    "--continue-at", "-",
                    "--output", str(part),
                    url
                ],
                check=True
            )

        assert part.stat().st_size == SIZE
        assert h5py.is_hdf5(part)

        os.link(part, H5AD)
        part.unlink()

    else:
        print("Existing H5AD retained")

    assert H5AD.stat().st_size == SIZE
    assert h5py.is_hdf5(H5AD)

    source_hash = sha256(H5AD)

    print("H5AD bytes:", SIZE)
    print("H5AD SHA256:", source_hash)

    print("\n=== MATRIX STRUCTURE ===")

    matrices = []
    features = {}
    obs_inventory = {}

    with h5py.File(H5AD, "r") as f:

        print("Root keys:", list(f.keys()))

        paths = ["X", "raw/X"]

        if "layers" in f:
            paths += [
                "layers/" + name
                for name in f["layers"].keys()
            ]

        for name in paths:

            result = inspect_matrix(f, name)

            if result is not None:

                assert result["shape"][0] == N

                matrices.append(result)

        print("\n=== OBS METADATA ===")

        obs = read_elem(f["obs"])

        assert len(obs) == N
        assert obs.index.is_unique

        print("Shape:", obs.shape)
        print("Columns:", list(obs.columns))

        for name in obs.columns:

            key = name.lower()

            if not any(
                term in key
                for term in (
                    "donor", "sample", "age",
                    "stage", "tissue", "region",
                    "cell_type", "celltype",
                    "cluster", "class",
                    "sex", "primary",
                    "batch", "umi",
                    "ncount", "total_count"
                )
            ):
                continue

            series = obs[name]

            info = {
                "unique": int(
                    series.nunique(dropna=False)
                ),
                "missing": int(series.isna().sum())
            }

            obs_inventory[name] = info

            print("\nFIELD:", name)
            print(info)

            if info["unique"] <= 60:
                print(
                    series.value_counts(
                        dropna=False
                    ).to_string()
                )

        print("\n=== GENE PANEL IDENTITY ===")

        for location in ("var", "raw/var"):

            if location not in f:
                continue

            var = read_elem(f[location])

            print("\nFEATURE TABLE:", location)
            print("Shape:", var.shape)
            print("Columns:", list(var.columns))

            if location == "var":
                assert len(var) == G

            assert var.index.is_unique

            if "feature_name" not in var.columns:

                features[location] = {
                    "status": "SYMBOL_COLUMN_HOLD"
                }

                continue

            idx = np.asarray(
                var.index.astype(str)
            )

            symbols = np.asarray(
                var["feature_name"].astype(str)
            )

            panel = {}

            for gene in PANEL:

                hits = np.flatnonzero(
                    symbols == gene
                )

                panel[gene] = idx[hits].tolist()

                print(
                    gene,
                    "matches=",len(hits),
                    "IDs=",panel[gene]
                )

            target_pass = (
                panel["GATAD2B"] ==
                ["ENSG00000143614"]
            )

            features[location] = {
                "genes": len(var),
                "panel": panel,
                "target_identity_pass": target_pass
            }

            print(
                "GATAD2B IDENTITY:",
                "PASS" if target_pass else "HOLD"
            )

    print("\n=== OUTPUT GENERATION ===")

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = ROOT / "results/step03i1b" / stamp
    out.mkdir(parents=True, exist_ok=False)

    summary = {
        "status":
            "STEP03I1B_STRUCTURE_DIAGNOSTIC_COMPLETE",
        "dataset_version": VERSION,
        "source_sha256": source_hash,
        "source_bytes": SIZE,
        "nuclei": N,
        "matrices": matrices,
        "features": features,
        "metadata_inventory": obs_inventory,
        "numeric_validation": "PENDING",
        "raw_umi_semantics": "PENDING",
        "atac_downloaded": False
    }

    (out/"summary.json").write_text(
        json.dumps(
            summary, indent=2, ensure_ascii=False
        )+"\n"
    )

    print("OUTPUT:", out)
    print(json.dumps(summary, indent=2))
    print(summary["status"])


if __name__ == "__main__":
    main()
