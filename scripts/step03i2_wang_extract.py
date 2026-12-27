import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

ROOT = Path(__file__).resolve().parents[1]

SOURCE = (
    ROOT / "data/raw/cellxgene/"
    "wang2025_a4310202.h5ad"
)

SOURCE_SHA256 = (
    "6d7b039bf95853abf022b2672d118dd39f111825ac35228acf0e1c2bdd36f970"
)

N = 232328
G = 35477
NNZ = 624429393
BLOCK_ROWS = 512

PANEL = {
    "GATAD2B": "ENSG00000143614",
    "GATAD2A": "ENSG00000167491",
    "CHD3": "ENSG00000170004",
    "CHD4": "ENSG00000111642",
    "MBD2": "ENSG00000134046",
    "MBD3": "ENSG00000071655",
    "HDAC1": "ENSG00000116478",
    "HDAC2": "ENSG00000196591",
    "MTA1": "ENSG00000182979",
    "MTA2": "ENSG00000149480",
    "MTA3": "ENSG00000057935",
    "RBBP4": "ENSG00000162521",
    "RBBP7": "ENSG00000102054"
}

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(
            f, "sha256"
        ).hexdigest()


def compare(label, first, second):

    first = np.asarray(first)
    second = np.asarray(second)

    assert first.shape == second.shape

    diff = first-second

    result = {
        "equal": int(np.sum(diff == 0)),
        "lower": int(np.sum(diff < 0)),
        "higher": int(np.sum(diff > 0)),
        "first_sum": int(first.sum()),
        "second_sum": int(second.sum()),
        "mean_absolute_difference": float(
            np.mean(np.abs(diff))
        ),
        "pearson": float(
            np.corrcoef(first,second)[0,1]
        )
    }

    print(label)
    print(json.dumps(result, indent=2))

    return result


def main():

    print("=== SOURCE PIN ===")

    assert SOURCE.stat().st_size == 2782116565
    assert sha256(SOURCE) == SOURCE_SHA256

    print("SOURCE PIN PASS")

    print("\n=== METADATA VALIDATION ===")

    with h5py.File(SOURCE, "r") as f:

        obs = read_elem(f["obs"])
        var = read_elem(f["raw/var"])

        assert len(obs) == N
        assert len(var) == G
        assert obs.index.is_unique
        assert var.index.is_unique

        fields = [
            "Sample_ID",
            "donor_id",
            "Estimated_postconceptional_age_in_days",
            "Group",
            "Region",
            "Class",
            "Subclass",
            "Type",
            "Type_updated",
            "Cluster",
            "sex",
            "tissue",
            "development_stage",
            "nCount_RNA",
            "nFeature_RNA",
            "is_primary_data"
        ]

        for name in fields:

            assert name in obs.columns, name

            assert not obs[name].isna().any(), name

        assert obs["donor_id"].nunique() == 27
        assert obs["Sample_ID"].nunique() == 38
        assert obs["is_primary_data"].eq(True).all()

        print("Donors: 27")
        print("Samples: 38")

        print("\n=== AUTHOR DEVELOPMENTAL GROUPS ===")
        print(obs["Group"].value_counts().to_string())

        print("\n=== AUTHOR CELL TYPE LABELS ===")
        print(obs["Type_updated"].value_counts().to_string())

        print("\n=== SAMPLE METADATA RECONCILIATION ===")

        sample_fields = [
            "donor_id",
            "Group",
            "Region",
            "Estimated_postconceptional_age_in_days",
            "sex"
        ]

        sample_group = obs.groupby(
            "Sample_ID", observed=True
        )

        for name in sample_fields:

            assert sample_group[name].nunique().max() == 1, (
                "Sample metadata conflict", name
            )

        sample_table = sample_group[
            sample_fields
        ].first()

        sample_table["nuclei"] = sample_group.size()

        print(sample_table.to_string())

        donor_group = obs.groupby(
            "donor_id", observed=True
        )

        for name in [
            "Group",
            "Estimated_postconceptional_age_in_days",
            "sex"
        ]:

            assert donor_group[name].nunique().max() == 1, (
                "Donor metadata conflict", name
            )

        assert int(sample_table["nuclei"].sum()) == N

        print("SAMPLE AND DONOR METADATA PASS")

        metadata_counts = pd.to_numeric(
            obs["nCount_RNA"]
        ).to_numpy(dtype=np.float64)

        metadata_features = pd.to_numeric(
            obs["nFeature_RNA"]
        ).to_numpy(dtype=np.float64)

        for values in (
            metadata_counts, metadata_features
        ):

            assert np.all(np.isfinite(values))
            assert np.all(values >= 0)
            assert np.all(values == np.floor(values))

        metadata_counts = metadata_counts.astype(np.int64)
        metadata_features = metadata_features.astype(np.int64)

        print("\n=== TARGET GENE IDENTITY ===")

        gene_ids = np.asarray(
            var.index.astype(str)
        )

        symbols = np.asarray(
            var["feature_name"].astype(str)
        )

        columns = []

        for gene, ensembl in PANEL.items():

            by_id = np.flatnonzero(
                gene_ids == ensembl
            )

            by_symbol = np.flatnonzero(
                symbols == gene
            )

            assert len(by_id) == len(by_symbol) == 1
            assert by_id[0] == by_symbol[0]

            columns.append(int(by_id[0]))

            print(
                gene, ensembl,
                "column=", int(by_id[0])
            )

        print("PANEL IDENTITY PASS")

        print("\n=== CSR STRUCTURAL VALIDATION ===")

        raw = f["raw/X"]

        assert raw.attrs["encoding-type"] == "csr_matrix"
        assert tuple(raw.attrs["shape"]) == (N,G)

        indptr = raw["indptr"][:]

        assert indptr.shape == (N+1,)
        assert indptr[0] == 0
        assert indptr[-1] == NNZ
        assert np.all(np.diff(indptr) >= 0)

        assert len(raw["data"]) == NNZ
        assert len(raw["indices"]) == NNZ

        print("CSR STRUCTURE PASS")

        print("\n=== FULL NUMERIC SCAN ===")

        totals = np.zeros(N, dtype=np.int64)
        detected = np.zeros(N, dtype=np.int64)

        extracted = np.zeros(
            (N,len(PANEL)), dtype=np.int64
        )

        scanned = 0
        explicit_zero = 0
        max_count = 0
        unsorted_blocks = 0

        last_report = -1

        for start in range(0,N,BLOCK_ROWS):

            stop = min(start+BLOCK_ROWS,N)

            lo = int(indptr[start])
            hi = int(indptr[stop])

            values = raw["data"][lo:hi]
            indices = raw["indices"][lo:hi]

            assert len(values) == len(indices)

            assert np.all(np.isfinite(values)), (
                "Nonfinite count", start
            )

            assert np.all(values >= 0), (
                "Negative count", start
            )

            assert np.all(values == np.floor(values)), (
                "Noninteger count", start
            )

            assert np.all(
                (indices >= 0) & (indices < G)
            ), ("Invalid gene index",start)

            zeros = int(np.sum(values == 0))

            explicit_zero += zeros

            if len(values):
                max_count = max(
                    max_count,
                    int(values.max())
                )

            block_ptr = indptr[start:stop+1]-lo

            matrix = sp.csr_matrix(
                (
                    values,
                    indices,
                    block_ptr
                ),
                shape=(stop-start,G)
            )

            if not matrix.has_sorted_indices:
                matrix.sort_indices()
                unsorted_blocks += 1

            assert matrix.has_canonical_format, (
                "Duplicate sparse coordinates",start
            )

            if zeros:
                matrix.eliminate_zeros()

            block_total = np.asarray(
                matrix.sum(
                    axis=1,
                    dtype=np.float64
                )
            ).ravel()

            assert np.all(
                block_total == np.floor(block_total)
            )

            totals[start:stop] = block_total.astype(
                np.int64
            )

            detected[start:stop] = np.diff(
                matrix.indptr
            )

            extracted[start:stop,:] = (
                matrix[:,columns].toarray()
                .astype(np.int64)
            )

            scanned += hi-lo

            progress = int(scanned/NNZ*100)

            if (
                progress//5 > last_report
                or stop == N
            ):
                print(
                    "SCAN:",
                    scanned, "/", NNZ,
                    f"({progress}%)"
                )
                last_report = progress//5

        assert scanned == NNZ
        assert np.all(totals > 0)

        assert np.all(
            extracted.sum(axis=1) <= totals
        )

    print("FULL NUMERIC QC PASS")
    print("Scanned entries:", scanned)
    print("Nonfinite: 0")
    print("Negative: 0")
    print("Noninteger: 0")
    print("Duplicate coordinates: 0")
    print("Explicit zeros:", explicit_zero)
    print("Locally sorted blocks:", unsorted_blocks)
    print("Maximum count:", max_count)

    print("\n=== COUNT SEMANTICS DIAGNOSTIC ===")

    count_match = compare(
        "raw/X total vs nCount_RNA",
        totals,
        metadata_counts
    )

    feature_match = compare(
        "raw/X detected features vs nFeature_RNA",
        detected,
        metadata_features
    )

    ratio = np.divide(
        totals,
        metadata_counts,
        out=np.full(N,np.nan),
        where=metadata_counts > 0
    )

    print("Total-count ratio quantiles:",
          np.nanquantile(
              ratio,[0,.25,.5,.75,1]
          ).tolist())

    if (
        count_match["equal"] == N
        and feature_match["equal"] == N
    ):
        semantics = "EXACT_METADATA_CONCORDANCE"

    elif count_match["higher"] == 0:
        semantics = "COUNTS_NOT_ABOVE_METADATA"

    else:
        semantics = "COUNT_ORIGIN_HOLD"

    print("COUNT DIAGNOSTIC:", semantics)

    print("\n=== PANEL EXPRESSION SUMMARY ===")

    panel_rows = []

    for i,gene in enumerate(PANEL):

        values = extracted[:,i]

        result = {
            "gene": gene,
            "ensembl": PANEL[gene],
            "positive_nuclei": int(
                np.sum(values > 0)
            ),
            "count_sum": int(values.sum()),
            "detection_fraction": float(
                np.mean(values > 0)
            ),
            "matrix_pooled_CPM": float(
                values.sum()/totals.sum()*1e6
            )
        }

        panel_rows.append(result)

        print(json.dumps(result))

    print("\n=== OUTPUT GENERATION ===")

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = ROOT/"results/step03i2"/stamp
    out.mkdir(parents=True,exist_ok=False)

    cells = obs[fields].copy()

    cells.insert(
        0,"Cell_ID",obs.index.astype(str)
    )

    cells["matrix_total_count"] = totals
    cells["matrix_detected_features"] = detected

    for i,gene in enumerate(PANEL):
        cells[gene] = extracted[:,i]

    cells.to_csv(
        out/"cell_counts.tsv.gz",
        sep="\t",
        index=False,
        compression={
            "method":"gzip",
            "mtime":0
        }
    )

    sample_table.to_csv(
        out/"sample_metadata.tsv",
        sep="\t"
    )

    pd.DataFrame(panel_rows).to_csv(
        out/"panel_summary.tsv",
        sep="\t",
        index=False
    )

    summary = {
        "status":
            "STEP03I2_NUMERIC_PASS_COUNT_SEMANTICS_REVIEW",

        "source_sha256": SOURCE_SHA256,
        "script_sha256": sha256(Path(__file__)),
        "nuclei": N,
        "genes": G,
        "donors": 27,
        "samples": 38,
        "scanned_entries": scanned,
        "matrix_total_count": int(totals.sum()),
        "explicit_zero": explicit_zero,
        "maximum_count": max_count,
        "numeric_qc": "PASS",
        "count_diagnostic": semantics,
        "raw_umi_origin_certified": False,
        "count_comparison": count_match,
        "feature_comparison": feature_match,
        "panel": panel_rows,
        "outputs": {
            p.name: sha256(p)
            for p in out.iterdir()
            if p.is_file()
        }
    }

    (out/"summary.json").write_text(
        json.dumps(
            summary,indent=2,ensure_ascii=False
        )+"\n"
    )

    print(json.dumps(summary,indent=2))
    print("OUTPUT:", out)
    print(summary["status"])


if __name__ == "__main__":
    main()
