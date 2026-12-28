from pathlib import Path
from datetime import datetime, timezone
import argparse
import json

import numpy as np
import pandas as pd

from step03j2a_zhu_replay import sha256, require

PINS = {
    "replay": (
        "results/step03j2b/20261227T132108286903Z/"
        "descriptive_contrasts_replay.tsv",
        "01ad7372152e4a4b22db60b5beea8f6cb"
        "47007d3422c786180806c51cee0883d",
    ),
    "frozen": (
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
    "fine": (
        "results/step03j2b/20261227T132108286903Z/"
        "donor_celltype_panel_replay.tsv",
        "43a92122caba81d107591bb5f51f3e64"
        "c50d032499ae8c3803c3a1bd90352236",
    ),
    "broad": (
        "results/step03j2b/20261227T132108286903Z/"
        "donor_broad_panel_replay.tsv",
        "f3a2bc2f7fd51b4fe711456c33f2c9e"
        "98668972bae7e3e359c59a3337bd68984",
    ),
    "sensitivity": (
        "results/step03j2b/20261227T132108286903Z/"
        "gatad2b_sensitivity_replay.tsv",
        "93400034456911b48d4ce62f5a0ca2"
        "c4d225c1b8ee380d42cc1f12c65f674798",
    ),
    "freeze": (
        "results/step03h7/20261227T110402387470Z/"
        "freeze_manifest.json",
        "034d20c7e530af4a94c79cbc0919bc40"
        "b8e9403140dbb63e60b9e289815ff9f2",
    ),
}

SCRIPT_PINS = {
    "scripts/step03j2a_zhu_extract.R":
        "03365999d36d9afc7c05fb1ac7074e7d"
        "c0265000cbeae2ad7a026acc0f1a9062",
    "scripts/step03j2a_zhu_replay.py":
        "401805e8e3e541e3a0bd92b47aa5f499"
        "7f90fac9ae4add0389fe1608c0ebc919",
    "scripts/step03j2b_zhu_aggregation.py":
        "6f41fbd2ff169f194de6b4bbeb06052e"
        "0df9f93c3838020f3c196719babc75cc",
}

KEYS = [
    "cell_type", "gene", "contrast", "metric", "min_nuclei"
]

RENAME = {
    "n_a": "donors_a",
    "n_b": "donors_b",
    "delta": "delta_b_minus_a",
    "ratio": "ratio_b_over_a",
    "deletion_min": "deletion_min_delta",
    "deletion_max": "deletion_max_delta",
    "deletion_stable": "deletion_sign_stable",
}

FLOAT_FIELDS = [
    "mean_a",
    "mean_b",
    "delta_b_minus_a",
    "ratio_b_over_a",
    "deletion_min_delta",
    "deletion_max_delta",
]

INT_FIELDS = [
    "donors_a",
    "donors_b",
    "deletion_scenarios",
]

EXPECTED_MAIN = {
    ("ALL", "prenatal_vs_postnatal"),
    ("ALL", "early_fetal_vs_late_fetal"),
    ("ALL", "early_fetal_vs_infant"),
    ("ALL", "early_fetal_vs_adult"),
    ("ALL", "late_fetal_vs_adult"),
    ("ALL", "infant_vs_adult"),
    ("EN_combined", "prenatal_vs_postnatal"),
    ("EN_combined", "early_fetal_vs_late_fetal"),
    ("IN_combined", "prenatal_vs_postnatal"),
    ("IN_combined", "early_fetal_vs_late_fetal"),
    ("IN_combined", "early_fetal_vs_infant"),
}


def strict_bool(series):
    values = series.astype(str).str.lower().str.strip()

    require(
        values.isin(["true", "false"]).all(),
        "Invalid boolean value",
    )

    return values.eq("true").to_numpy()


def complete_replay(frame):
    result = frame.rename(columns=RENAME).copy()

    a = result["donors_a"]
    b = result["donors_b"]

    require((a >= 2).all(), "Insufficient left donors")
    require((b >= 2).all(), "Insufficient right donors")

    result["deletion_scenarios"] = a + b + a * b

    return result


def compare_tables(replay, reference):
    require(
        not replay.duplicated(KEYS).any(),
        "Duplicate replay keys",
    )
    require(
        not reference.duplicated(KEYS).any(),
        "Duplicate reference keys",
    )

    x = replay.set_index(KEYS).sort_index()
    y = reference.set_index(KEYS).sort_index()

    pd.testing.assert_index_equal(x.index, y.index)

    errors = {}

    for field in INT_FIELDS:
        a = x[field].to_numpy(dtype=float)
        b = y[field].to_numpy(dtype=float)

        require(np.isfinite(a).all(), field)
        require(np.isfinite(b).all(), field)
        require((a == np.floor(a)).all(), field)
        require((b == np.floor(b)).all(), field)
        require(np.array_equal(a, b), field + " mismatch")

    for field in FLOAT_FIELDS:
        a = x[field].to_numpy(dtype=float)
        b = y[field].to_numpy(dtype=float)

        require(not np.isinf(a).any(), field)
        require(not np.isinf(b).any(), field)

        if field != "ratio_b_over_a":
            require(np.isfinite(a).all(), field)
            require(np.isfinite(b).all(), field)

        np.testing.assert_allclose(
            a, b,
            rtol=1e-9,
            atol=5e-8,
            equal_nan=(field == "ratio_b_over_a"),
            err_msg=field,
        )

        finite = np.isfinite(a) & np.isfinite(b)

        errors[field] = (
            float(np.max(np.abs(a[finite] - b[finite])))
            if finite.any() else None
        )

    require(
        np.array_equal(
            strict_bool(x["deletion_sign_stable"]),
            strict_bool(y["deletion_sign_stable"]),
        ),
        "Deletion stability mismatch",
    )

    return {
        "rows": len(x),
        "max_absolute_errors": errors,
        "deletion_scenarios": int(
            x["deletion_scenarios"].sum()
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    paths = {}
    hashes = {}

    print("=== SOURCE AND SCRIPT PINS ===")

    for name, (relative, expected) in PINS.items():
        path = root / relative
        observed = sha256(path)

        require(observed == expected, "Pin mismatch: " + name)

        paths[name] = path
        hashes[relative] = observed

        print(name, "PASS")

    for relative, expected in SCRIPT_PINS.items():
        observed = sha256(root / relative)

        require(observed == expected, "Script pin: " + relative)

        hashes[relative] = observed
        print(relative, "PASS")

    print("=== FULL CONTRAST RECONCILIATION ===")

    replay = complete_replay(
        pd.read_csv(paths["replay"], sep="\t")
    )

    reference = pd.read_csv(paths["frozen"], sep="\t")

    require(len(replay) == 2730, "Replay row count")
    require(len(reference) == 2730, "Reference row count")

    audit = compare_tables(replay, reference)

    print(json.dumps(audit, indent=2))
    print("2730 CONTRASTS RECONCILIATION PASS")

    print("=== PRIMARY GATAD2B RESULTS ===")

    primary = replay[
        (replay["gene"] == "GATAD2B")
        & (replay["min_nuclei"] == 50)
        & (replay["metric"] == "distributed_pooled_cpm")
    ].copy()

    mask = [
        (group, contrast) in EXPECTED_MAIN
        for group, contrast in zip(
            primary["cell_type"],
            primary["contrast"],
            strict=True,
        )
    ]

    primary = primary.loc[mask]

    require(len(primary) == 11, "Primary row count")

    primary_reference = pd.read_csv(paths["main"], sep="\t")

    primary_audit = compare_tables(primary, primary_reference)

    print(json.dumps(primary_audit, indent=2))
    print("11 PRIMARY CONTRASTS RECONCILIATION PASS")

    print("=== THRESHOLD SENSITIVITY CHECK ===")

    sensitivity = replay[
        (replay["gene"] == "GATAD2B")
        & (replay["contrast"] == "prenatal_vs_postnatal")
        & replay["cell_type"].isin([
            "ALL", "EN_combined", "IN_combined"
        ])
    ]

    require(len(sensitivity) == 36, "Sensitivity inventory")

    inhibitory = sensitivity[
        (sensitivity["cell_type"] == "IN_combined")
        & (sensitivity["metric"] == "distributed_pooled_cpm")
    ]

    require(
        set(inhibitory["min_nuclei"]) == {10, 30, 50, 100},
        "Threshold mismatch",
    )
    require(
        (inhibitory["delta_b_minus_a"] < 0).all(),
        "Direction mismatch",
    )
    require(
        strict_bool(inhibitory["deletion_sign_stable"]).all(),
        "Inhibitory stability mismatch",
    )

    print("INHIBITORY CPM: 4/4 THRESHOLDS STABLE")

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step03j2c" / stamp
    out.mkdir(parents=True, exist_ok=False)

    verified = out / "verified_contrasts.tsv"

    replay.to_csv(
        verified, sep="\t", index=False, mode="x"
    )

    summary = {
        "status": "STEP03J2C_ZHU_NUMERIC_REPRODUCIBILITY_PASS",
        "nuclei": 45549,
        "donors": 12,
        "genes": 13,
        "full_contrast_audit": audit,
        "primary_contrast_audit": primary_audit,
        "inhibitory_stable_thresholds": 4,
        "count_semantics": (
            "Distributed integer expression counts; "
            "uncorrected UMI not established"
        ),
        "statistical_inference": "NOT_PERFORMED",
        "inputs": hashes,
        "script_sha256": sha256(Path(__file__)),
        "outputs": {
            verified.name: sha256(verified),
        },
    }

    with (out / "summary.json").open("x") as handle:
        json.dump(summary, handle, indent=2)

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print(summary["status"])


if __name__ == "__main__":
    main()
