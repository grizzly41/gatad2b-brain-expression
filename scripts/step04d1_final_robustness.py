from pathlib import Path
from datetime import datetime, timezone
import argparse
import itertools
import json

import numpy as np
import pandas as pd

from step04a2_cross_atlas_development import require, sha256

PINS = {
    "development": (
        "results/step04a2/20261228T004258240654Z/"
        "all_developmental_contrasts.tsv",
        "afb351a6184f3e79ffb509ce2dbe323435"
        "c44ab51ff93a306bae6c54473748d7",
    ),
    "neuronal": (
        "results/step04b1/20261228T005632637031Z/"
        "neuronal_contrasts.tsv",
        "fe065bc9093f8f3f99a2476ff18b6753"
        "f87637e425534a6398fc883a587ffbee",
    ),
    "ratio": (
        "results/step04c1/20261228T010059283392Z/"
        "gatad2b_gatad2a_contrasts.tsv",
        "6c3d29d68baeaddd7df5845a7edd9c47d"
        "310edb53d86c66f911dbb30c174f83b",
    ),
    "paired_ratio": (
        "results/step04c1/20261228T010059283392Z/"
        "paired_neuronal_BA_contrasts.tsv",
        "bd7b628c8fd0dc49c288099179050cc7"
        "d98cef0ec904a3c452235716150239ee",
    ),
    "donor_log": (
        "results/step04c2/20261228T010400364595Z/"
        "donor_log_expression.tsv",
        "08fea2df988d84fa57a54ed4368d6a2b1"
        "41cdac93bf5f3b472c3e28143cf521c",
    ),
}

MAIN_SCOPES = {
    ("Velmeshev", "FC_source:Velmeshev"),
    ("Zhu", "ALL"),
    ("Wang", "PFC"),
    ("Wang", "V1"),
}

THRESHOLDS = [10, 30, 50, 100]


def load(root):
    frames = {}

    for name, (relative, expected) in PINS.items():
        path = root / relative

        require(
            sha256(path) == expected,
            "Input hash mismatch: " + name,
        )

        frames[name] = pd.read_csv(
            path, sep="\t", dtype={"donor": str}
        )

        print(name, "PIN PASS")

    return frames


def is_true(series):
    return series.astype(str).str.lower().eq("true")


def primary_scope(frame):
    mask = [
        (d, c) in MAIN_SCOPES
        for d, c in zip(
            frame["dataset"],
            frame["cohort"],
            strict=True,
        )
    ]

    return frame.loc[mask].copy()


def effect(a, b):
    if len(a) < 2 or len(b) < 2:
        return {
            "n_fetal": len(a),
            "n_infant": len(b),
            "status": "COVERAGE_HOLD",
        }

    mean_delta = float(b.mean() - a.mean())

    median_delta = float(np.median(b) - np.median(a))

    deletions = []

    for i, j in itertools.product(
        [None, *range(len(a))],
        [None, *range(len(b))],
    ):
        if i is None and j is None:
            continue

        aa = a if i is None else np.delete(a, i)
        bb = b if j is None else np.delete(b, j)

        deletions.append(float(bb.mean() - aa.mean()))

    lo, hi = min(deletions), max(deletions)

    return {
        "n_fetal": len(a),
        "n_infant": len(b),
        "status": "DESCRIPTIVE_ONLY",
        "mean_delta": mean_delta,
        "median_delta": median_delta,
        "mean_median_sign_agreement": bool(
            np.sign(mean_delta) == np.sign(median_delta)
        ),
        "deletion_min": lo,
        "deletion_max": hi,
        "deletion_stable": bool(
            (mean_delta < 0 and hi < 0)
            or (mean_delta > 0 and lo > 0)
        ),
    }


def stage_effect(rows, field):
    a = rows.loc[
        rows["stage"] == "fetal", field
    ].dropna().to_numpy(dtype=float)

    b = rows.loc[
        rows["stage"] == "infant", field
    ].dropna().to_numpy(dtype=float)

    return effect(a, b)


def make_pairs(table):
    keys = [
        "dataset", "cohort", "donor",
        "source_stage", "stage",
    ]

    en = table[table["group"] == "EN"]
    inh = table[table["group"] == "IN"]

    pairs = en.merge(
        inh,
        on=keys,
        how="inner",
        suffixes=("_EN", "_IN"),
        validate="one_to_one",
    )

    pairs["Q_A"] = pairs["log_A_IN"] - pairs["log_A_EN"]
    pairs["Q_B"] = pairs["log_B_IN"] - pairs["log_B_EN"]
    pairs["Q_BA"] = pairs["Q_B"] - pairs["Q_A"]

    return pairs


def paired_eligible(pairs, threshold):
    return pairs[
        (pairs["nuclei_EN"] >= threshold)
        & (pairs["nuclei_IN"] >= threshold)
        & pairs["Q_BA"].notna()
    ].copy()


def location_sensitivity(pairs):
    output = []

    for threshold in THRESHOLDS:
        rows = paired_eligible(pairs, threshold)

        wang = rows[
            (rows["dataset"] == "Wang")
            & rows["cohort"].isin(["PFC", "V1"])
        ]

        for region in ["PFC", "V1"]:
            group = wang[wang["cohort"] == region]

            for metric in ["Q_A", "Q_B", "Q_BA"]:
                output.append({
                    "scope": "Wang_full_" + region,
                    "threshold": threshold,
                    "metric": metric,
                    **stage_effect(group, metric),
                })

        pfc = wang[wang["cohort"] == "PFC"]
        v1 = wang[wang["cohort"] == "V1"]

        common = pfc.merge(
            v1,
            on="donor",
            suffixes=("_PFC", "_V1"),
            validate="one_to_one",
        )

        require(
            common["stage_PFC"].eq(
                common["stage_V1"]
            ).all(),
            "Wang regional stage mismatch",
        )

        common["stage"] = common["stage_PFC"]

        print(
            "Wang common-region donors",
            threshold,
            "fetal:",
            int(common["stage"].eq("fetal").sum()),
            "infant:",
            int(common["stage"].eq("infant").sum()),
        )

        for metric in ["Q_A", "Q_B", "Q_BA"]:
            common[metric + "_average"] = (
                common[metric + "_PFC"]
                + common[metric + "_V1"]
            ) / 2

            for suffix in ["PFC", "V1", "average"]:
                output.append({
                    "scope": "Wang_common_" + suffix,
                    "threshold": threshold,
                    "metric": metric,
                    **stage_effect(
                        common,
                        metric + "_" + suffix,
                    ),
                })

    return pd.DataFrame(output)


def velmeshev_source_sensitivity(pairs):
    output = []

    for threshold in THRESHOLDS:
        eligible = paired_eligible(pairs, threshold)

        rows = eligible[
            eligible["dataset"] == "Velmeshev"
        ]

        for cohort, group in rows.groupby("cohort"):
            for metric in ["Q_A", "Q_B", "Q_BA"]:
                output.append({
                    "cohort": cohort,
                    "threshold": threshold,
                    "metric": metric,
                    **stage_effect(group, metric),
                })

    return pd.DataFrame(output)


def equal_source_sensitivity(source, pairs):
    result = []

    requested = [
        "FC_source:Velmeshev",
        "FC_source:Herring",
    ]

    for threshold in THRESHOLDS:
        eligible_pairs = paired_eligible(pairs, threshold)

        eligible_pairs = eligible_pairs[
            (eligible_pairs["dataset"] == "Velmeshev")
            & (eligible_pairs["stage"].isin(["fetal", "infant"]))
        ]

        donor_sets = {
            cohort: set(
                eligible_pairs.loc[
                    eligible_pairs["cohort"] == cohort,
                    "donor",
                ]
            )
            for cohort in requested
        }

        overlap = len(
            donor_sets[requested[0]]
            & donor_sets[requested[1]]
        )

        for metric in ["Q_A", "Q_B", "Q_BA"]:
            rows = source[
                (source["threshold"] == threshold)
                & (source["metric"] == metric)
                & source["cohort"].isin(requested)
            ]

            valid = rows[
                rows["status"] == "DESCRIPTIVE_ONLY"
            ]

            if len(valid) != 2:
                result.append({
                    "threshold": threshold,
                    "metric": metric,
                    "status": "COVERAGE_HOLD",
                })
                continue

            result.append({
                "threshold": threshold,
                "metric": metric,
                "status": "DESCRIPTIVE_ONLY",
                "sources": 2,
                "overlapping_source_donor_ids": overlap,
                "equal_source_mean_delta": float(
                    valid["mean_delta"].mean()
                ),
                "source_min_delta": float(
                    valid["mean_delta"].min()
                ),
                "source_max_delta": float(
                    valid["mean_delta"].max()
                ),
                "same_negative_direction": bool(
                    (valid["mean_delta"] < 0).all()
                ),
                "same_positive_direction": bool(
                    (valid["mean_delta"] > 0).all()
                ),
            })

    return pd.DataFrame(result)


def estimator_sensitivity(pairs):
    output = []

    for threshold in THRESHOLDS:
        eligible = paired_eligible(pairs, threshold)

        for (dataset, cohort), rows in eligible.groupby(
            ["dataset", "cohort"], sort=True
        ):
            if (dataset, cohort) not in MAIN_SCOPES:
                continue

            for metric in ["Q_A", "Q_B", "Q_BA"]:
                output.append({
                    "dataset": dataset,
                    "cohort": cohort,
                    "threshold": threshold,
                    "metric": metric,
                    **stage_effect(rows, metric),
                })

    return pd.DataFrame(output)


def claim_inventory(frames):
    results = []

    for claim, frame, value, stable in [
        (
            "GATAD2B_fetal_to_infant",
            frames["development"],
            "log2_ratio",
            "deletion_sign_stable",
        ),
        (
            "GATAD2B_IN_EN_change",
            frames["neuronal"],
            "delta",
            "deletion_stable",
        ),
        (
            "GATAD2B_GATAD2A_cell_group_ratio",
            frames["ratio"],
            "delta",
            "deletion_stable",
        ),
        (
            "GATAD2B_GATAD2A_paired_IN_EN",
            frames["paired_ratio"],
            "delta",
            "deletion_stable",
        ),
    ]:
        primary = frame[is_true(frame["primary"])]

        for r in primary.to_dict("records"):
            eligible = r["status"] == "DESCRIPTIVE_ONLY"

            v = r.get(value, np.nan)

            results.append({
                "claim": claim,
                "dataset": r["dataset"],
                "cohort": r["cohort"],
                "group": r.get("group", "ALL"),
                "n_fetal": r["n_fetal"],
                "n_infant": r["n_infant"],
                "status": r["status"],
                "effect": v,
                "direction": (
                    "NEGATIVE" if eligible and v < 0
                    else "POSITIVE" if eligible and v > 0
                    else "ZERO" if eligible
                    else "HOLD"
                ),
                "deletion_stable": (
                    str(r.get(stable)).lower() == "true"
                    if eligible else None
                ),
            })

    return pd.DataFrame(results)


def threshold_inventory(frames):
    rows = []

    for name, metric, value, threshold_field, stable in [
        (
            "development", None, "log2_ratio",
            "min_nuclei", "deletion_sign_stable"
        ),
        (
            "neuronal", "log2_IN_over_EN", "delta",
            "min_nuclei_per_group", "deletion_stable"
        ),
        (
            "ratio", None, "delta",
            "min_nuclei", "deletion_stable"
        ),
        (
            "paired_ratio", None, "delta",
            "min_nuclei_per_group", "deletion_stable"
        ),
    ]:
        table = primary_scope(frames[name])

        if metric is not None:
            table = table[table["metric"] == metric]

        for r in table.to_dict("records"):
            rows.append({
                "analysis": name,
                "dataset": r["dataset"],
                "cohort": r["cohort"],
                "group": r.get("group", "ALL"),
                "threshold": r[threshold_field],
                "n_fetal": r["n_fetal"],
                "n_infant": r["n_infant"],
                "effect": r.get(value, np.nan),
                "status": r["status"],
                "deletion_stable": r.get(stable),
            })

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    print("=== INPUT PINS ===")

    frames = load(root)

    pairs = make_pairs(frames["donor_log"])

    require(
        not pairs.duplicated(
            ["dataset", "cohort", "donor"]
        ).any(),
        "Duplicate paired donor",
    )

    print("=== PRIMARY SCIENTIFIC CLAIMS ===")

    claims = claim_inventory(frames)
    print(claims.to_string(index=False))

    print("=== THRESHOLD ROBUSTNESS ===")

    thresholds = threshold_inventory(frames)

    print(
        thresholds[
            thresholds["analysis"] == "paired_ratio"
        ].to_string(index=False)
    )

    print("=== WANG COMMON DONOR REGION SENSITIVITY ===")

    location = location_sensitivity(pairs)

    print(location[
        (location["threshold"] == 50)
        & (location["metric"] == "Q_BA")
    ].to_string(index=False))

    print("=== VELMESHEV SOURCE SENSITIVITY ===")

    source = velmeshev_source_sensitivity(pairs)

    print(source[
        (source["threshold"] == 50)
        & (source["metric"] == "Q_BA")
    ].to_string(index=False))

    print("=== EQUAL-SOURCE DESCRIPTIVE SENSITIVITY ===")

    standard = equal_source_sensitivity(source, pairs)

    print(standard[
        standard["threshold"] == 50
    ].to_string(index=False))

    print("=== MEAN VERSUS MEDIAN SENSITIVITY ===")

    estimator = estimator_sensitivity(pairs)

    print(estimator[
        (estimator["threshold"] == 50)
        & (estimator["metric"] == "Q_BA")
    ].to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04d1" / stamp
    out.mkdir(parents=True, exist_ok=False)

    files = {
        "primary_claim_inventory.tsv": claims,
        "threshold_robustness.tsv": thresholds,
        "wang_common_donor_sensitivity.tsv": location,
        "velmeshev_source_sensitivity.tsv": source,
        "equal_source_sensitivity.tsv": standard,
        "mean_median_sensitivity.tsv": estimator,
    }

    for name, frame in files.items():
        frame.to_csv(
            out / name, sep="\t", index=False, mode="x"
        )

    counts = (
        claims.groupby(
            ["claim", "direction"]
        ).size()
        .rename("conditions")
        .reset_index()
    )

    summary = {
        "status": "STEP04D1_ROBUSTNESS_EVALUATION_COMPLETE",
        "primary_claim_rows": len(claims),
        "claim_direction_counts": counts.to_dict("records"),
        "threshold_rows": len(thresholds),
        "wang_region_sensitivity_rows": len(location),
        "source_sensitivity_rows": len(source),
        "equal_source_rows": len(standard),
        "estimator_sensitivity_rows": len(estimator),
        "inputs": {
            relative: digest
            for relative, digest in PINS.values()
        },
        "script_sha256": sha256(Path(__file__)),
        "limitations": [
            "Overlapping cohorts not independent",
            "Wang identifier families partly confounded with stage",
            "Equal-source descriptive average is not meta-analysis",
            "Common donor analysis is within Wang only",
            "No cross-study donor independence certification",
            "No confirmatory statistical or causal inference",
        ],
        "outputs": {
            name: sha256(out / name)
            for name in files
        },
    }

    with (out / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2)

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print(summary["status"])


if __name__ == "__main__":
    main()
