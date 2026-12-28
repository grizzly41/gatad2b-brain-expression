from pathlib import Path
from datetime import datetime, timezone
import argparse
import json

import numpy as np
import pandas as pd

from step04a2_cross_atlas_development import (
    checked_read,
    harmonize,
    require,
    sha256,
    PINS,
    effect as expression_effect,
)

from step04b1_paired_neuronal_development import (
    group_identity,
    effect as paired_effect,
    ZHU_PIN,
    PRIMARY,
)

PANEL = [
    "GATAD2B", "GATAD2A",
    "CHD3", "CHD4",
    "MBD2", "MBD3",
    "HDAC1", "HDAC2",
    "MTA1", "MTA2", "MTA3",
    "RBBP4", "RBBP7",
]

PARENT_PINS = {
    "scripts/step04a2_cross_atlas_development.py":
        "618e8a0b1d3c9c56e3ff4f9db962b50e"
        "b2f47e04924714e16b83682e6d03e109",
    "scripts/step04b1_paired_neuronal_development.py":
        "306ca335c1e3195cf7a3b1136dab50d75"
        "99fe542ce1656269702b6d5d3ffb544",
}

THRESHOLDS = [10, 30, 50, 100]
SEED = 20261228


def build_velmeshev(frame):
    fc = frame[frame["region_broad"] == "FC"]

    scopes = {
        "ALL_REGIONS": frame,
        "FC_all_sources": fc,
    }

    for name, subset in fc.groupby("dataset"):
        scopes[f"FC_source:{name}"] = subset

    rows = []

    for cohort, subset in scopes.items():
        subset = subset.copy()

        subset["group"] = subset["lineage"].map(
            group_identity
        )

        groups = {
            "ALL": subset,
            "EN": subset[subset["group"] == "EN"],
            "IN": subset[subset["group"] == "IN"],
        }

        for group, cells in groups.items():
            for donor, donor_rows in cells.groupby("donor"):

                require(
                    donor_rows["age_range"].nunique() == 1,
                    "Conflicting donor stages",
                )

                n = int(donor_rows["n_nuclei"].sum())
                library = int(donor_rows["total_umi"].sum())

                for gene in PANEL:
                    rows.append({
                        "dataset": "Velmeshev",
                        "cohort": cohort,
                        "donor": str(donor),
                        "source_stage": (
                            donor_rows["age_range"].iloc[0]
                        ),
                        "group": group,
                        "gene": gene,
                        "nuclei": n,
                        "count": int(
                            donor_rows[f"{gene}_umi"].sum()
                        ),
                        "library": library,
                        "positive": int(
                            donor_rows[f"{gene}_positive"].sum()
                        ),
                    })

    return rows


def build_zhu(root, fine):
    relative, expected = ZHU_PIN
    path = root / relative

    require(
        sha256(path) == expected,
        "Zhu broad panel pin",
    )

    broad = pd.read_csv(
        path, sep="\t", dtype={"donor_id": str}
    )

    selected = pd.concat([
        fine[fine["cell_type"] == "ALL"],
        broad[broad["cell_type"].isin([
            "EN_combined", "IN_combined"
        ])],
    ], ignore_index=True)

    labels = {
        "ALL": "ALL",
        "EN_combined": "EN",
        "IN_combined": "IN",
    }

    return [{
        "dataset": "Zhu",
        "cohort": "ALL",
        "donor": str(r.donor_id),
        "source_stage": r.stage,
        "group": labels[r.cell_type],
        "gene": r.gene,
        "nuclei": int(r.nuclei),
        "count": int(r.distributed_count_sum),
        "library": int(r.distributed_library_sum),
        "positive": int(r.positive_nuclei),
    } for r in selected.itertuples()
        if r.gene in PANEL]


def build_wang(frame):
    scope = frame["region"].isin(["PFC", "V1"])

    selected = frame[
        scope & (
            (
                (frame["resolution"] == "ALL")
                & (frame["cell_type"] == "ALL")
            )
            | (
                (frame["resolution"] == "Subclass")
                & frame["cell_type"].isin([
                    "Glutamatergic neuron",
                    "GABAergic neuron",
                ])
            )
        )
    ]

    labels = {
        "ALL": "ALL",
        "Glutamatergic neuron": "EN",
        "GABAergic neuron": "IN",
    }

    return [{
        "dataset": "Wang",
        "cohort": r.region,
        "donor": str(r.donor_id),
        "source_stage": r.stage,
        "group": labels[r.cell_type],
        "gene": r.gene,
        "nuclei": int(r.nuclei),
        "count": int(r.count_sum),
        "library": int(r.library_sum),
        "positive": int(r.positive_nuclei),
    } for r in selected.itertuples()
        if r.gene in PANEL]


def validate_panel(table):
    keys = [
        "dataset", "cohort", "donor", "group", "gene"
    ]

    require(
        not table.duplicated(keys).any(),
        "Duplicate donor-group-gene keys",
    )

    require((table["nuclei"] > 0).all(), "Empty group")
    require((table["library"] > 0).all(), "Empty library")
    require((table["count"] >= 0).all(), "Negative count")

    require(
        (table["count"] <= table["library"]).all(),
        "Count exceeds library",
    )

    require(
        table["positive"].ge(0).all()
        and table["positive"].le(table["nuclei"]).all(),
        "Invalid detection count",
    )

    for _, rows in table.groupby(keys[:-1]):

        require(
            set(rows["gene"]) == set(PANEL),
            "Incomplete NuRD panel",
        )

        require(
            rows["nuclei"].nunique() == 1
            and rows["library"].nunique() == 1,
            "Gene-specific denominator mismatch",
        )

        require(
            rows["source_stage"].nunique() == 1,
            "Conflicting stage labels",
        )


def build_ratios(table):
    keys = [
        "dataset", "cohort", "donor",
        "source_stage", "stage", "group", "nuclei",
    ]

    selected = table[
        table["gene"].isin(["GATAD2A", "GATAD2B"])
    ]

    ratios = selected.pivot(
        index=keys,
        columns="gene",
        values="count",
    ).reset_index()

    require(
        ratios[["GATAD2A", "GATAD2B"]].notna().all().all(),
        "Incomplete A/B pair",
    )

    valid = (
        (ratios["GATAD2A"] > 0)
        & (ratios["GATAD2B"] > 0)
    )

    ratios["log2_B_over_A"] = np.nan

    ratios.loc[valid, "log2_B_over_A"] = np.log2(
        ratios.loc[valid, "GATAD2B"]
        / ratios.loc[valid, "GATAD2A"]
    )

    ratios["ratio_defined"] = valid

    return ratios


def analyze_panel(table, rng):
    results = []

    for (dataset, cohort, group, gene), rows in table.groupby(
        ["dataset", "cohort", "group", "gene"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[rows["nuclei"] >= threshold]

            a = eligible.loc[
                eligible["stage"] == "fetal", "cpm"
            ].to_numpy(dtype=float)

            b = eligible.loc[
                eligible["stage"] == "infant", "cpm"
            ].to_numpy(dtype=float)

            item = {
                "dataset": dataset,
                "cohort": cohort,
                "group": group,
                "gene": gene,
                "min_nuclei": threshold,
                "n_fetal": len(a),
                "n_infant": len(b),
                "status": "DESCRIPTIVE_ONLY",
            }

            if len(a) < 2 or len(b) < 2:
                item["status"] = "INSUFFICIENT_DONORS"
            else:
                item.update(expression_effect(a, b, rng))

            results.append(item)

    return pd.DataFrame(results)


def analyze_ratios(ratios, rng):
    results = []

    for (dataset, cohort, group), rows in ratios.groupby(
        ["dataset", "cohort", "group"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[rows["nuclei"] >= threshold]

            fetal = eligible[
                eligible["stage"] == "fetal"
            ]

            infant = eligible[
                eligible["stage"] == "infant"
            ]

            a = fetal["log2_B_over_A"].dropna().to_numpy()
            b = infant["log2_B_over_A"].dropna().to_numpy()

            item = {
                "dataset": dataset,
                "cohort": cohort,
                "group": group,
                "min_nuclei": threshold,
                "n_fetal": len(a),
                "n_infant": len(b),
                "undefined_fetal": len(fetal) - len(a),
                "undefined_infant": len(infant) - len(b),
                "primary": (
                    (dataset, cohort) in PRIMARY
                    and threshold == 50
                ),
                "status": "DESCRIPTIVE_ONLY",
            }

            if len(a) < 2 or len(b) < 2:
                item["status"] = "INSUFFICIENT_DEFINED_RATIOS"
            else:
                item.update(paired_effect(a, b, rng))

                item["ratio_change"] = 2.0 ** item["delta"]
                item["percent_change"] = (
                    100 * (item["ratio_change"] - 1)
                )

            results.append(item)

    return pd.DataFrame(results)


def analyze_neuronal_ratio(ratios, rng):
    keys = ["dataset", "cohort", "donor"]

    en = ratios[ratios["group"] == "EN"]
    inh = ratios[ratios["group"] == "IN"]

    pairs = en.merge(
        inh,
        on=keys,
        how="outer",
        suffixes=("_EN", "_IN"),
        validate="one_to_one",
        indicator=True,
    )

    both = pairs["_merge"].eq("both")

    require(
        pairs.loc[both, "stage_EN"].eq(
            pairs.loc[both, "stage_IN"]
        ).all(),
        "Neuronal paired stage mismatch",
    )

    require(
        pairs.loc[both, "source_stage_EN"].eq(
            pairs.loc[both, "source_stage_IN"]
        ).all(),
        "Neuronal source-stage mismatch",
    )

    pairs["IN_minus_EN_log2_B_over_A"] = (
        pairs["log2_B_over_A_IN"]
        - pairs["log2_B_over_A_EN"]
    )

    results = []

    for (dataset, cohort), rows in pairs.groupby(
        ["dataset", "cohort"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[
                rows["_merge"].eq("both")
                & (rows["nuclei_EN"] >= threshold)
                & (rows["nuclei_IN"] >= threshold)
            ]

            a = eligible.loc[
                eligible["stage_EN"] == "fetal",
                "IN_minus_EN_log2_B_over_A",
            ].dropna().to_numpy()

            b = eligible.loc[
                eligible["stage_EN"] == "infant",
                "IN_minus_EN_log2_B_over_A",
            ].dropna().to_numpy()

            item = {
                "dataset": dataset,
                "cohort": cohort,
                "min_nuclei_per_group": threshold,
                "n_fetal": len(a),
                "n_infant": len(b),
                "primary": (
                    (dataset, cohort) in PRIMARY
                    and threshold == 50
                ),
                "status": "DESCRIPTIVE_ONLY",
            }

            if len(a) < 2 or len(b) < 2:
                item["status"] = "INSUFFICIENT_PAIRED_DONORS"
            else:
                item.update(paired_effect(a, b, rng))

                item["relative_ratio_change"] = (
                    2.0 ** item["delta"]
                )

            results.append(item)

    return pairs, pd.DataFrame(results)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    print("=== PARENT SCRIPT PINS ===")

    for relative, expected in PARENT_PINS.items():
        require(
            sha256(root / relative) == expected,
            "Parent mismatch: " + relative,
        )
        print(relative, "PASS")

    print("=== SYNTHETIC RATIO CHECK ===")

    require(
        np.log2(8 / 4) == 1,
        "Synthetic B/A ratio",
    )

    synthetic = paired_effect(
        np.array([1.0, 2.0]),
        np.array([0.0, 0.5]),
        np.random.default_rng(SEED),
    )

    require(
        synthetic["delta"] == -1.25,
        "Synthetic ratio contrast",
    )

    print("SYNTHETIC CHECK PASS")

    vel = checked_read(root, "Velmeshev")
    zhu = checked_read(root, "Zhu")
    wang = checked_read(root, "Wang")

    table = pd.DataFrame(
        build_velmeshev(vel)
        + build_zhu(root, zhu)
        + build_wang(wang)
    )

    validate_panel(table)

    table["stage"] = [
        harmonize(dataset, stage)
        for dataset, stage in zip(
            table["dataset"],
            table["source_stage"],
            strict=True,
        )
    ]

    table["cpm"] = (
        1e6 * table["count"] / table["library"]
    )

    table["detection"] = (
        table["positive"] / table["nuclei"]
    )

    ratios = build_ratios(table)

    rng = np.random.default_rng(SEED)

    print("=== NURD PANEL CONTRASTS ===")

    panel = analyze_panel(table, rng)

    print("Panel contrast rows:", len(panel))

    print("=== GATAD2B/GATAD2A DONOR RATIOS ===")

    results = analyze_ratios(ratios, rng)

    primary = results[results["primary"]].copy()

    require(
        len(primary) == 12,
        "Unexpected primary ratio inventory",
    )

    print(primary.to_string(index=False))

    print("=== PAIRED NEURONAL B/A CONTRASTS ===")

    pairs, paired = analyze_neuronal_ratio(ratios, rng)

    paired_primary = paired[paired["primary"]]

    require(
        len(paired_primary) == 4,
        "Unexpected paired primary inventory",
    )

    print(paired_primary.to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04c1" / stamp
    out.mkdir(parents=True, exist_ok=False)

    files = {
        "nurd_donor_panel.tsv": table,
        "nurd_panel_contrasts.tsv": panel,
        "gatad2b_gatad2a_donor_ratios.tsv": ratios,
        "gatad2b_gatad2a_contrasts.tsv": results,
        "primary_BA_contrasts.tsv": primary,
        "paired_neuronal_BA_donor.tsv": pairs,
        "paired_neuronal_BA_contrasts.tsv": paired,
        "primary_paired_neuronal_BA.tsv": paired_primary,
    }

    for name, frame in files.items():
        frame.to_csv(
            out / name,
            sep="\t",
            index=False,
            mode="x",
        )

    n_primary = int(
        primary["status"].eq("DESCRIPTIVE_ONLY").sum()
    )

    n_paired = int(
        paired_primary[
            "status"
        ].eq("DESCRIPTIVE_ONLY").sum()
    )

    status = (
        "STEP04C1_NURD_DESCRIPTIVE_PASS"
        if n_primary == 12 and n_paired == 4
        else "STEP04C1_PASS_WITH_COVERAGE_HOLDS"
    )

    summary = {
        "status": status,
        "genes": len(PANEL),
        "donor_panel_rows": len(table),
        "panel_contrast_rows": len(panel),
        "cell_group_ratio_rows": len(ratios),
        "ratio_contrast_rows": len(results),
        "primary_ratio_eligible": n_primary,
        "primary_ratio_requested": 12,
        "primary_paired_eligible": n_paired,
        "primary_paired_requested": 4,
        "seed": SEED,
        "inputs": {
            PINS[name][0]: PINS[name][1]
            for name in ["Velmeshev", "Zhu", "Wang"]
        } | {ZHU_PIN[0]: ZHU_PIN[1]},
        "parent_scripts": PARENT_PINS,
        "script_sha256": sha256(Path(__file__)),
        "limitations": [
            "Distributed count semantics vary by study",
            "Expression ratios are not protein stoichiometry",
            "Undefined zero-expression ratios not imputed",
            "Broad neuronal group composition may vary",
            "Stage and source may be confounded",
            "No pooled cross-study estimate",
            "No confirmatory statistical inference",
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
    print(status)


if __name__ == "__main__":
    main()
