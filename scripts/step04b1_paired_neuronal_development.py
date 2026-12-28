from pathlib import Path
from datetime import datetime, timezone
import argparse
import itertools
import json

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from step04a2_cross_atlas_development import (
    checked_read,
    harmonize,
    require,
    sha256,
    PINS,
)

ZHU_PIN = (
    "results/step03h6b/20261227T110059238067Z/"
    "donor_broad_celltype_panel.tsv",
    "2ece54c64793990afd01cefa1f082f2f"
    "2c23e21fcdf7fdb5364aef6bd407ea5c",
)

PARENT_SCRIPT_PIN = (
    "618e8a0b1d3c9c56e3ff4f9db962b50e"
    "b2f47e04924714e16b83682e6d03e109"
)

PRIMARY = {
    ("Velmeshev", "FC_source:Velmeshev"),
    ("Zhu", "ALL"),
    ("Wang", "PFC"),
    ("Wang", "V1"),
}

THRESHOLDS = [10, 30, 50, 100]
DRAWS = 10000
SEED = 20261228

GROUP_ALIASES = {
    "EN": {
        "en", "exneu", "exn", "en_combined",
        "excitatory", "excitatory neuron",
        "excitatory neurons",
    },
    "IN": {
        "in", "inneu", "inn", "in_combined",
        "inhibitory", "inhibitory neuron",
        "inhibitory neurons",
    },
}


def group_identity(label):
    s = str(label).strip().lower()

    for group, aliases in GROUP_ALIASES.items():
        if s in aliases:
            return group

    return None


def build_velmeshev(frame):
    fc = frame[frame["region_broad"] == "FC"]

    scopes = {
        "ALL_REGIONS": frame,
        "FC_all_sources": fc,
    }

    for name, group in fc.groupby("dataset"):
        scopes[f"FC_source:{name}"] = group

    rows = []

    print("Velmeshev lineages:", sorted(
        set(frame["lineage"])
    ))

    for cohort, group in scopes.items():
        group = group.copy()

        group["neuronal_group"] = group[
            "lineage"
        ].map(group_identity)

        selected = group[group["neuronal_group"].notna()]

        require(
            set(selected["neuronal_group"]) == {"EN", "IN"},
            "Velmeshev neuronal mapping incomplete: " + cohort,
        )

        for (donor, label), subset in selected.groupby(
            ["donor", "neuronal_group"]
        ):
            require(
                subset["age_range"].nunique() == 1,
                "Conflicting donor stage",
            )

            n = int(subset["n_nuclei"].sum())
            lib = int(subset["total_umi"].sum())
            count = int(subset["GATAD2B_umi"].sum())
            pos = int(subset["GATAD2B_positive"].sum())

            require(n > 0 and lib > 0, "Empty neuronal group")
            require(0 <= count <= lib, "Invalid counts")
            require(0 <= pos <= n, "Invalid detection")

            rows.append({
                "dataset": "Velmeshev",
                "cohort": cohort,
                "donor": str(donor),
                "source_stage": subset["age_range"].iloc[0],
                "neuronal_group": label,
                "nuclei": n,
                "cpm": 1e6 * count / lib,
                "detection": pos / n,
            })

    return rows


def build_zhu(root):
    relative, expected = ZHU_PIN
    path = root / relative

    require(sha256(path) == expected, "Zhu broad pin")

    frame = pd.read_csv(path, sep="\t", dtype={"donor_id": str})

    selected = frame[
        (frame["gene"] == "GATAD2B")
        & frame["cell_type"].isin([
            "EN_combined", "IN_combined"
        ])
    ]

    require(len(selected) == 24, "Zhu broad inventory")

    return [{
        "dataset": "Zhu",
        "cohort": "ALL",
        "donor": str(r.donor_id),
        "source_stage": r.stage,
        "neuronal_group": group_identity(r.cell_type),
        "nuclei": int(r.nuclei),
        "cpm": float(r.distributed_pooled_cpm),
        "detection": float(r.positive_fraction),
    } for r in selected.itertuples()]


def build_wang(frame):
    mapping = {
        "Glutamatergic neuron": "EN",
        "GABAergic neuron": "IN",
    }

    selected = frame[
        (frame["gene"] == "GATAD2B")
        & (frame["resolution"] == "Subclass")
        & frame["region"].isin(["PFC", "V1"])
        & frame["cell_type"].isin(mapping)
    ].copy()

    require(
        set(selected["cell_type"]) == set(mapping),
        "Required Wang neuronal subclasses missing",
    )

    require(
        set(selected["region"]) == {"PFC", "V1"},
        "Required Wang regions missing",
    )

    require(
        not selected.duplicated(
            ["region", "donor_id", "cell_type"]
        ).any(),
        "Duplicate Wang donor-subclass rows",
    )

    selected["neuronal_group"] = selected[
        "cell_type"
    ].map(mapping)

    print("=== WANG VERIFIED CLASSIFICATION ===")
    print("Resolution: Subclass")
    print(mapping)

    coverage = (
        selected.groupby([
            "region", "neuronal_group", "stage"
        ])["donor_id"]
        .nunique()
        .rename("donors")
        .reset_index()
    )

    print(coverage.to_string(index=False))

    return [{
        "dataset": "Wang",
        "cohort": r.region,
        "donor": str(r.donor_id),
        "source_stage": r.stage,
        "neuronal_group": r.neuronal_group,
        "nuclei": int(r.nuclei),
        "cpm": float(r.matrix_CPM),
        "detection": float(r.positive_fraction),
    } for r in selected.itertuples()]


def pair_donors(table):
    keys = ["dataset", "cohort", "donor"]

    require(
        not table.duplicated(keys + ["neuronal_group"]).any(),
        "Duplicate donor neuronal group",
    )

    en = table[
        table["neuronal_group"] == "EN"
    ].drop(columns="neuronal_group")

    inh = table[
        table["neuronal_group"] == "IN"
    ].drop(columns="neuronal_group")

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
        pairs.loc[both, "source_stage_EN"].eq(
            pairs.loc[both, "source_stage_IN"]
        ).all(),
        "Paired donor stage conflict",
    )

    pairs["source_stage"] = (
        pairs["source_stage_EN"].combine_first(
            pairs["source_stage_IN"]
        )
    )

    pairs["harmonized_stage"] = [
        harmonize(dataset, stage)
        for dataset, stage in zip(
            pairs["dataset"],
            pairs["source_stage"],
            strict=True,
        )
    ]

    pairs["complete_pair"] = both

    valid = (
        both
        & (pairs["cpm_EN"] > 0)
        & (pairs["cpm_IN"] > 0)
    )

    pairs["log2_IN_over_EN"] = np.nan

    pairs.loc[valid, "log2_IN_over_EN"] = np.log2(
        pairs.loc[valid, "cpm_IN"]
        / pairs.loc[valid, "cpm_EN"]
    )

    pairs["detection_IN_minus_EN"] = (
        pairs["detection_IN"] - pairs["detection_EN"]
    )

    return pairs


def effect(a, b, rng):
    ma = float(a.mean())
    mb = float(b.mean())
    delta = mb - ma

    deletion = []

    for i, j in itertools.product(
        [None, *range(len(a))],
        [None, *range(len(b))],
    ):
        if i is None and j is None:
            continue

        aa = a if i is None else np.delete(a, i)
        bb = b if j is None else np.delete(b, j)

        deletion.append(float(bb.mean() - aa.mean()))

    lo, hi = min(deletion), max(deletion)

    aa = rng.choice(
        a, size=(DRAWS, len(a)), replace=True
    ).mean(axis=1)

    bb = rng.choice(
        b, size=(DRAWS, len(b)), replace=True
    ).mean(axis=1)

    boot_lo, boot_hi = np.quantile(
        bb - aa, [0.025, 0.975]
    )

    return {
        "mean_fetal": ma,
        "mean_infant": mb,
        "delta": delta,
        "deletion_min": lo,
        "deletion_max": hi,
        "deletion_scenarios": len(deletion),
        "deletion_stable": bool(
            (delta < 0 and hi < 0)
            or (delta > 0 and lo > 0)
        ),
        "bootstrap_low": float(boot_lo),
        "bootstrap_high": float(boot_hi),
    }


def analyze(pairs):
    result = []
    coverage = []

    rng = np.random.default_rng(SEED)

    for (dataset, cohort), rows in pairs.groupby(
        ["dataset", "cohort"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[
                rows["complete_pair"]
                & (rows["nuclei_EN"] >= threshold)
                & (rows["nuclei_IN"] >= threshold)
            ]

            for stage in ["fetal", "infant"]:
                all_stage = rows[
                    rows["harmonized_stage"] == stage
                ]

                stage_eligible = eligible[
                    eligible["harmonized_stage"] == stage
                ]

                coverage.append({
                    "dataset": dataset,
                    "cohort": cohort,
                    "stage": stage,
                    "min_nuclei_per_group": threshold,
                    "donors_observed": len(all_stage),
                    "complete_pairs": int(
                        all_stage["complete_pair"].sum()
                    ),
                    "threshold_eligible_pairs": len(
                        stage_eligible
                    ),
                    "positive_expression_pairs": int(
                        stage_eligible[
                            "log2_IN_over_EN"
                        ].notna().sum()
                    ),
                })

            for metric in [
                "log2_IN_over_EN",
                "detection_IN_minus_EN",
            ]:
                a = eligible.loc[
                    eligible["harmonized_stage"] == "fetal",
                    metric,
                ].dropna().to_numpy(dtype=float)

                b = eligible.loc[
                    eligible["harmonized_stage"] == "infant",
                    metric,
                ].dropna().to_numpy(dtype=float)

                item = {
                    "dataset": dataset,
                    "cohort": cohort,
                    "metric": metric,
                    "min_nuclei_per_group": threshold,
                    "n_fetal": len(a),
                    "n_infant": len(b),
                    "primary": (
                        (dataset, cohort) in PRIMARY
                        and threshold == 50
                        and metric == "log2_IN_over_EN"
                    ),
                    "status": "DESCRIPTIVE_ONLY",
                }

                if len(a) < 2 or len(b) < 2:
                    item["status"] = "INSUFFICIENT_PAIRED_DONORS"
                    result.append(item)
                    continue

                item.update(effect(a, b, rng))

                if metric == "log2_IN_over_EN":
                    item["relative_ratio_change"] = (
                        2.0 ** item["delta"]
                    )
                    item["relative_percent_change"] = (
                        100 * (
                            item["relative_ratio_change"] - 1
                        )
                    )

                result.append(item)

    return pd.DataFrame(result), pd.DataFrame(coverage)


def plot(primary, out):
    rows = primary[
        primary["status"] == "DESCRIPTIVE_ONLY"
    ].reset_index(drop=True)

    if rows.empty:
        return []

    fig, ax = plt.subplots(
        figsize=(9, max(4, 0.8 * len(rows) + 1.5))
    )

    labels = []

    for i, r in rows.iterrows():
        color = "#218981" if r["delta"] < 0 else "#a65c40"

        ax.hlines(
            i,
            r["deletion_min"],
            r["deletion_max"],
            linewidth=2,
            color=color,
        )

        ax.scatter(i * 0 + r["delta"], i, color=color, s=55)

        labels.append(
            f'{r["dataset"]} | {r["cohort"]} '
            f'({r["n_fetal"]}/{r["n_infant"]})'
        )

    ax.axvline(0, color="black", linestyle="--")
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.2)

    ax.set_xlabel(
        "Infant minus fetal mean donor log2(IN / EN)"
    )

    ax.set_title("GATAD2B paired neuronal developmental contrast")

    fig.text(
        0.5, 0.02,
        "Lines indicate donor-deletion ranges, "
        "not confidence intervals.",
        fontsize=8,
        ha="center",
    )

    fig.tight_layout(rect=(0, 0.06, 1, 1))

    names = [
        "Fig04B_paired_neuronal_GATAD2B.pdf",
        "Fig04B_paired_neuronal_GATAD2B.png",
    ]

    for name in names:
        fig.savefig(out / name, dpi=300, bbox_inches="tight")

    plt.close(fig)

    return names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    require(
        sha256(
            root / "scripts/step04a2_cross_atlas_development.py"
        ) == PARENT_SCRIPT_PIN,
        "Parent script mismatch",
    )

    test = effect(
        np.array([1.0, 2.0]),
        np.array([0.0, 0.5]),
        np.random.default_rng(SEED),
    )

    require(test["delta"] == -1.25, "Synthetic delta")
    require(test["deletion_scenarios"] == 8, "Synthetic deletion")
    require(test["deletion_stable"], "Synthetic stability")

    print("SYNTHETIC SELFTEST PASS")

    vel = checked_read(root, "Velmeshev")
    wang = checked_read(root, "Wang")

    table = pd.DataFrame(
        build_velmeshev(vel)
        + build_zhu(root)
        + build_wang(wang)
    )

    require(
        np.isfinite(table["cpm"]).all(),
        "Nonfinite CPM",
    )

    require(
        (table["cpm"] >= 0).all(),
        "Negative CPM",
    )

    require(
        table["detection"].between(0, 1).all(),
        "Invalid detection fraction",
    )

    pairs = pair_donors(table)
    results, coverage = analyze(pairs)
    primary = results[results["primary"]].copy()

    require(
        len(primary) == len(PRIMARY),
        "Primary cohort inventory",
    )

    print("=== PAIRED DONOR COVERAGE ===")
    print(coverage.to_string(index=False))

    print("=== PRIMARY NEURONAL CONTRASTS ===")
    print(primary.to_string(index=False))

    print("=== THRESHOLD SENSITIVITY ===")

    print(results[
        (results["metric"] == "log2_IN_over_EN")
        & results["cohort"].isin([
            "FC_source:Velmeshev", "ALL", "PFC", "V1"
        ])
    ].to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04b1" / stamp
    out.mkdir(parents=True, exist_ok=False)

    tables = {
        "neuronal_donor_expression.tsv": table,
        "paired_donor_expression.tsv": pairs,
        "paired_donor_coverage.tsv": coverage,
        "neuronal_contrasts.tsv": results,
        "primary_neuronal_contrasts.tsv": primary,
    }

    for name, frame in tables.items():
        frame.to_csv(
            out / name,
            sep="\t",
            index=False,
            mode="x",
        )

    figures = plot(primary, out)

    eligible = primary[
        primary["status"] == "DESCRIPTIVE_ONLY"
    ]

    negative = eligible[eligible["delta"] < 0]

    stable_negative = negative[
        negative["deletion_stable"].eq(True)
    ]

    status = (
        "STEP04B1_PAIRED_NEURONAL_DESCRIPTIVE_PASS"
        if len(eligible) == len(primary)
        else "STEP04B1_PASS_WITH_COVERAGE_HOLDS"
    )

    summary = {
        "status": status,
        "neuronal_donor_rows": len(table),
        "paired_scope_donor_rows": len(pairs),
        "contrast_rows": len(results),
        "primary_requested": len(primary),
        "primary_eligible": len(eligible),
        "primary_negative": len(negative),
        "primary_stable_negative": len(stable_negative),
        "bootstrap_draws": DRAWS,
        "seed": SEED,
        "inputs": {
            PINS["Velmeshev"][0]: PINS["Velmeshev"][1],
            PINS["Wang"][0]: PINS["Wang"][1],
            ZHU_PIN[0]: ZHU_PIN[1],
        },
        "parent_script_sha256": PARENT_SCRIPT_PIN,
        "script_sha256": sha256(Path(__file__)),
        "limitations": [
            "Broad cell groups are analyst-defined",
            "Within-group subtype composition may vary",
            "Zero-expression ratios are undefined, not imputed",
            "Approximate developmental stage harmonization",
            "Stage, region and source may be confounded",
            "No pooled cross-study effect",
            "No causal or confirmatory statistical inference",
        ],
        "outputs": {
            name: sha256(out / name)
            for name in [*tables, *figures]
        },
    }

    with (out / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2)

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print(status)


if __name__ == "__main__":
    main()
