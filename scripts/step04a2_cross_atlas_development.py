from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import itertools
import json
import math

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


PINS = {
    "BrainSpan": (
        "results/step02/20261225T075330514747Z/"
        "donor_region_expression.tsv",
        "94b4d1711f0ad501d73422dcdf7e4dcb9"
        "adb92d5918cec58f42dcd7afd10a754",
    ),
    "Velmeshev": (
        "results/step03e/20261226T173413606867Z/"
        "donor_atomic_strata.tsv",
        "fdfc42d0645c2dba4945834115038d84e"
        "03b746e5d5831b05530a6e645c17ff0",
    ),
    "Zhu": (
        "results/step03h6a/20261227T105819871152Z/"
        "donor_celltype_panel.tsv",
        "bc58402d0a558eaeae60286e65c3107833"
        "cc22870c7812e15679637a9ce1e759",
    ),
    "Wang": (
        "results/step03i3/20261227T125808649698Z/"
        "donor_pseudobulk_panel.tsv",
        "3d4e380bd326141bc08f18deacad0ff72"
        "b5834ee2d138c559950c861748ac0a3",
    ),
}

PRIMARY = {
    ("BrainSpan", "DFC"),
    ("BrainSpan", "V1C"),
    ("Velmeshev", "FC_source:Velmeshev"),
    ("Zhu", "ALL"),
    ("Wang", "PFC"),
    ("Wang", "V1"),
}

VEL_INFANT_LABELS = {
    "0-1 years",
    "0-1 year",
    "0-1 yrs",
    "0-1 yr",
    "<1 year",
    "<1 yr",
    "<1 years",
    "infancy",
    "infant",
    "birth to 1 year",
}

THRESHOLDS = [10, 30, 50, 100]
BOOTSTRAP_DRAWS = 10000
SEED = 20261228


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    h = hashlib.sha256()

    with open(path, "rb") as stream:
        for block in iter(
            lambda: stream.read(8 * 1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


def checked_read(root, key):
    relative, expected = PINS[key]
    path = root / relative

    require(path.is_file(), "Missing: " + relative)

    observed = sha256(path)

    require(observed == expected, "Hash mismatch: " + key)

    print(key, observed, "PIN PASS")

    return pd.read_csv(
        path,
        sep="\t",
        dtype={
            "donor_id": str,
            "donor": str,
        },
    )


def harmonize(dataset, stage):
    s = str(stage).strip()

    if dataset == "BrainSpan":
        return {
            "14–26 pcw": "fetal",
            "<1 yr": "infant",
        }.get(s, "other")

    if dataset == "Zhu":
        return {
            "early_fetal": "fetal",
            "late_fetal": "fetal",
            "infant": "infant",
        }.get(s, "other")

    if dataset == "Wang":
        return {
            "Second_trimester": "fetal",
            "Infancy": "infant",
        }.get(s, "other")

    if dataset == "Velmeshev":
        v = (
            s.lower()
            .replace("–", "-")
            .replace("—", "-")
        )

        if v == "2nd trimester":
            return "fetal"

        if v in VEL_INFANT_LABELS:
            return "infant"

        return "other"

    raise ValueError(dataset)


def build_brainspan(frame):
    require(len(frame) == 524, "BrainSpan row count")

    require(
        frame["donor_id"].nunique() == 42,
        "BrainSpan donor count",
    )

    require(
        set(frame["ensembl_gene_id"])
        == {"ENSG00000143614"},
        "BrainSpan gene identity",
    )

    rows = []

    for r in frame.itertuples():
        rows.append({
            "dataset": "BrainSpan",
            "cohort": r.structure_acronym,
            "donor": str(r.donor_id),
            "source_stage": r.stage,
            "source_age": str(r.age),
            "source": "BrainSpan",
            "nuclei": np.nan,
            "value": float(r.RPKM),
            "detection": np.nan,
            "unit": "RPKM",
        })

    return rows


def build_velmeshev(frame):
    require(
        int(frame["n_nuclei"].sum()) == 709372,
        "Velmeshev nucleus sum",
    )

    require(
        frame["donor"].nunique() == 106,
        "Velmeshev donor count",
    )

    require(
        int(frame["GATAD2B_umi"].sum()) == 632128,
        "Velmeshev target count sum",
    )

    require(
        int(frame["total_umi"].sum()) == 3372199618,
        "Velmeshev library count sum",
    )

    fc = frame[frame["region_broad"] == "FC"]

    scopes = {
        "ALL_REGIONS": frame,
        "FC_all_sources": fc,
    }

    for dataset, subset in fc.groupby("dataset"):
        scopes[f"FC_source:{dataset}"] = subset

    require(
        "FC_source:Velmeshev" in scopes,
        "Missing Velmeshev FC cohort",
    )

    rows = []

    for cohort, subset in scopes.items():
        for donor, group in subset.groupby("donor"):

            require(
                group["age_range"].nunique() == 1,
                f"Conflicting stage: {cohort}/{donor}",
            )

            n = int(group["n_nuclei"].sum())
            library = int(group["total_umi"].sum())
            target = int(group["GATAD2B_umi"].sum())
            positive = int(group["GATAD2B_positive"].sum())

            require(n > 0 and library > 0, "Empty donor")
            require(0 <= target <= library, "Invalid count")
            require(0 <= positive <= n, "Invalid detection")

            stage = group["age_range"].iloc[0]

            rows.append({
                "dataset": "Velmeshev",
                "cohort": cohort,
                "donor": str(donor),
                "source_stage": stage,
                "source_age": stage,
                "source": ";".join(sorted(
                    set(group["dataset"].astype(str))
                )),
                "nuclei": n,
                "value": 1e6 * target / library,
                "detection": positive / n,
                "unit": "UMI_CPM",
            })

    return rows


def build_zhu(frame):
    selected = frame[
        (frame["gene"] == "GATAD2B")
        & (frame["cell_type"] == "ALL")
    ]

    require(len(selected) == 12, "Zhu donor count")

    require(
        int(selected["nuclei"].sum()) == 45549,
        "Zhu nucleus count",
    )

    rows = []

    for r in selected.itertuples():
        rows.append({
            "dataset": "Zhu",
            "cohort": "ALL",
            "donor": str(r.donor_id),
            "source_stage": r.stage,
            "source_age": (
                f"{r.source_age} {r.source_age_unit}"
            ),
            "source": "Zhu",
            "nuclei": int(r.nuclei),
            "value": float(r.distributed_pooled_cpm),
            "detection": float(r.positive_fraction),
            "unit": "distributed_CPM",
        })

    return rows


def build_wang(frame):
    selected = frame[
        (frame["gene"] == "GATAD2B")
        & (frame["resolution"] == "ALL")
        & (frame["cell_type"] == "ALL")
        & frame["region"].isin(["ALL_REGIONS", "PFC", "V1"])
    ]

    whole = selected[selected["region"] == "ALL_REGIONS"]

    require(
        len(whole) == 27,
        "Wang all-region donor count",
    )

    require(
        int(whole["nuclei"].sum()) == 232328,
        "Wang nucleus count",
    )

    require(
        set(selected["region"])
        == {"ALL_REGIONS", "PFC", "V1"},
        "Missing Wang scope",
    )

    rows = []

    for r in selected.itertuples():
        donor = str(r.donor_id)

        # Identifier family only; not a certified batch label.
        family = (
            "ARK" if donor.startswith("ARK")
            else "NIH" if donor.startswith("NIH")
            else "OTHER"
        )

        rows.append({
            "dataset": "Wang",
            "cohort": r.region,
            "donor": donor,
            "source_stage": r.stage,
            "source_age": str(r.age_days) + " source_days",
            "source": family,
            "nuclei": int(r.nuclei),
            "value": float(r.matrix_CPM),
            "detection": float(r.positive_fraction),
            "unit": "matrix_CPM",
        })

    return rows


def log_ratio(a, b):
    if a <= 0 or b <= 0:
        return np.nan

    return math.log2(b / a)


def deletion_range(a, b):
    differences = []
    ratios = []

    for i, j in itertools.product(
        [None, *range(len(a))],
        [None, *range(len(b))],
    ):
        if i is None and j is None:
            continue

        aa = a if i is None else np.delete(a, i)
        bb = b if j is None else np.delete(b, j)

        ma = float(aa.mean())
        mb = float(bb.mean())

        differences.append(mb - ma)
        ratios.append(log_ratio(ma, mb))

    finite = [x for x in ratios if np.isfinite(x)]

    return {
        "deletion_scenarios": len(differences),
        "deletion_delta_min": min(differences),
        "deletion_delta_max": max(differences),
        "deletion_log2_min": min(finite) if finite else np.nan,
        "deletion_log2_max": max(finite) if finite else np.nan,
        "deletion_log2_defined": len(finite),
    }


def effect(a, b, rng):
    ma = float(a.mean())
    mb = float(b.mean())

    ratio = mb / ma if ma > 0 else np.nan
    log2 = log_ratio(ma, mb)

    aa = rng.choice(
        a, size=(BOOTSTRAP_DRAWS, len(a)), replace=True
    ).mean(axis=1)

    bb = rng.choice(
        b, size=(BOOTSTRAP_DRAWS, len(b)), replace=True
    ).mean(axis=1)

    delta_boot = bb - aa
    ok = (aa > 0) & (bb > 0)

    boot_log = np.log2(bb[ok] / aa[ok])

    lo, hi = (
        np.quantile(boot_log, [0.025, 0.975])
        if len(boot_log)
        else (np.nan, np.nan)
    )

    deletion = deletion_range(a, b)

    delta = mb - ma

    stable = (
        (delta < 0 and deletion["deletion_delta_max"] < 0)
        or
        (delta > 0 and deletion["deletion_delta_min"] > 0)
    )

    return {
        "mean_fetal": ma,
        "mean_infant": mb,
        "median_fetal": float(np.median(a)),
        "median_infant": float(np.median(b)),
        "delta": delta,
        "ratio": ratio,
        "log2_ratio": log2,
        "percent_change": 100 * (ratio - 1),
        "median_log2_ratio": log_ratio(
            float(np.median(a)),
            float(np.median(b)),
        ),
        "bootstrap_log2_low": float(lo),
        "bootstrap_log2_high": float(hi),
        "bootstrap_valid_log2": int(ok.sum()),
        "bootstrap_delta_low": float(
            np.quantile(delta_boot, 0.025)
        ),
        "bootstrap_delta_high": float(
            np.quantile(delta_boot, 0.975)
        ),
        "deletion_sign_stable": bool(stable),
        **deletion,
    }


def analyze(table):
    results = []
    rng = np.random.default_rng(SEED)

    for (dataset, cohort), rows in table.groupby(
        ["dataset", "cohort"], sort=True
    ):
        thresholds = (
            [0] if dataset == "BrainSpan" else THRESHOLDS
        )

        for threshold in thresholds:
            eligible = (
                rows if dataset == "BrainSpan"
                else rows[rows["nuclei"] >= threshold]
            )

            fetal = eligible[
                eligible["harmonized_stage"] == "fetal"
            ]

            infant = eligible[
                eligible["harmonized_stage"] == "infant"
            ]

            primary = (
                (dataset, cohort) in PRIMARY
                and threshold == (
                    0 if dataset == "BrainSpan" else 50
                )
            )

            source_a = sorted(set(fetal["source"]))
            source_b = sorted(set(infant["source"]))

            units = set(rows["unit"])
            require(len(units) == 1, "Mixed units")

            item = {
                "dataset": dataset,
                "cohort": cohort,
                "primary": primary,
                "unit": next(iter(units)),
                "min_nuclei": threshold,
                "n_fetal": len(fetal),
                "n_infant": len(infant),
                "source_stage_fetal": ";".join(sorted(
                    set(fetal["source_stage"])
                )),
                "source_stage_infant": ";".join(sorted(
                    set(infant["source_stage"])
                )),
                "source_labels_fetal": ";".join(source_a),
                "source_labels_infant": ";".join(source_b),
                "status": "DESCRIPTIVE_ONLY",
            }

            if len(fetal) < 2 or len(infant) < 2:
                item["status"] = "INSUFFICIENT_DONORS"
                results.append(item)
                continue

            require(
                not (
                    set(fetal["donor"]) & set(infant["donor"])
                ),
                "Overlapping age-group donor IDs",
            )

            a = fetal["value"].to_numpy(dtype=float)
            b = infant["value"].to_numpy(dtype=float)

            item.update(effect(a, b, rng))

            if dataset != "BrainSpan":
                item["detection_delta"] = float(
                    infant["detection"].mean()
                    - fetal["detection"].mean()
                )

            results.append(item)

    return pd.DataFrame(results)


def plot_primary(results, out):
    selected = results[
        results["primary"]
        & results["status"].eq("DESCRIPTIVE_ONLY")
    ].dropna(subset=["log2_ratio"]).copy()

    if selected.empty:
        return []

    selected = selected.sort_values(
        ["dataset", "cohort"]
    ).reset_index(drop=True)

    fig, ax = plt.subplots(
        figsize=(9, max(4.5, 0.65 * len(selected) + 2))
    )

    colors = {
        "BrainSpan": "#4c78a8",
        "Velmeshev": "#59a14f",
        "Zhu": "#e15759",
        "Wang": "#9c755f",
    }

    labels = []

    for i, r in selected.iterrows():
        color = colors[r["dataset"]]

        labels.append(
            f'{r["dataset"]} | {r["cohort"]} '
            f'({r["n_fetal"]}/{r["n_infant"]})'
        )

        if (
            np.isfinite(r["deletion_log2_min"])
            and np.isfinite(r["deletion_log2_max"])
        ):
            ax.hlines(
                i,
                r["deletion_log2_min"],
                r["deletion_log2_max"],
                color=color,
                linewidth=2,
            )

        ax.scatter(
            r["log2_ratio"],
            i,
            color=color,
            s=45,
            zorder=3,
        )

    ax.axvline(0, color="black", linestyle="--", alpha=0.7)
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()

    ax.set_xlabel(
        "log2(infant / fetal donor-mean expression)"
    )

    ax.set_title("GATAD2B: cross-atlas developmental contrasts")

    ax.grid(axis="x", alpha=0.2)

    fig.text(
        0.5, 0.015,
        "Lines: donor-deletion ranges, not confidence intervals. "
        "No pooled cross-study estimate.",
        ha="center",
        fontsize=8,
    )

    fig.tight_layout(rect=(0, 0.06, 1, 1))

    names = [
        "Fig04A_GATAD2B_cross_atlas.pdf",
        "Fig04A_GATAD2B_cross_atlas.png",
    ]

    for name in names:
        fig.savefig(out / name, dpi=300, bbox_inches="tight")

    plt.close(fig)

    return names


def selftest():
    require(
        log_ratio(4, 2) == -1.0,
        "Log-ratio test",
    )

    require(
        np.isnan(log_ratio(0, 1)),
        "Zero denominator test",
    )

    deletion = deletion_range(
        np.array([3.0, 4.0]),
        np.array([1.0, 2.0]),
    )

    require(
        deletion["deletion_scenarios"] == 8,
        "Deletion count test",
    )

    require(
        deletion["deletion_delta_max"] < 0,
        "Deletion stability test",
    )

    print("SYNTHETIC SELFTEST PASS")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    selftest()

    print("=== INPUT PINS ===")

    frames = {
        name: checked_read(root, name)
        for name in PINS
    }

    rows = (
        build_brainspan(frames["BrainSpan"])
        + build_velmeshev(frames["Velmeshev"])
        + build_zhu(frames["Zhu"])
        + build_wang(frames["Wang"])
    )

    table = pd.DataFrame(rows)

    require(
        not table.duplicated(
            ["dataset", "cohort", "donor"]
        ).any(),
        "Duplicate donor within cohort",
    )

    require(
        np.isfinite(table["value"]).all(),
        "Nonfinite expression",
    )

    require(
        (table["value"] >= 0).all(),
        "Negative expression",
    )

    table["harmonized_stage"] = [
        harmonize(dataset, stage)
        for dataset, stage in zip(
            table["dataset"],
            table["source_stage"],
            strict=True,
        )
    ]

    print("=== SOURCE STAGE COVERAGE ===")

    coverage = (
        table.groupby([
            "dataset",
            "cohort",
            "source_stage",
            "harmonized_stage",
        ])
        .size()
        .rename("donors")
        .reset_index()
    )

    print(coverage.to_string(index=False))

    print("=== CROSS-ATLAS DESCRIPTIVE ANALYSIS ===")

    results = analyze(table)

    primary = results[results["primary"]].copy()

    require(len(primary) == len(PRIMARY), "Primary inventory")

    print(primary[[
        "dataset",
        "cohort",
        "n_fetal",
        "n_infant",
        "mean_fetal",
        "mean_infant",
        "log2_ratio",
        "percent_change",
        "deletion_sign_stable",
        "status",
    ]].to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04a2" / stamp
    out.mkdir(parents=True, exist_ok=False)

    tables = {
        "harmonized_donor_expression.tsv": table,
        "stage_coverage.tsv": coverage,
        "all_developmental_contrasts.tsv": results,
        "primary_developmental_contrasts.tsv": primary,
    }

    for name, frame in tables.items():
        frame.to_csv(
            out / name, sep="\t", index=False, mode="x"
        )

    figures = plot_primary(results, out)

    eligible = primary[
        primary["status"] == "DESCRIPTIVE_ONLY"
    ]

    held = primary[
        primary["status"] != "DESCRIPTIVE_ONLY"
    ][["dataset", "cohort", "status"]]

    negative = eligible[eligible["log2_ratio"] < 0]

    status = (
        "STEP04A2_CROSS_ATLAS_DESCRIPTIVE_PASS"
        if held.empty else
        "STEP04A2_PASS_WITH_COVERAGE_HOLDS"
    )

    files = [*tables, *figures]

    summary = {
        "status": status,
        "donor_cohort_rows": len(table),
        "contrast_rows": len(results),
        "primary_requested": len(primary),
        "primary_eligible": len(eligible),
        "primary_negative": len(negative),
        "primary_coverage_holds": held.to_dict("records"),
        "bootstrap_draws": BOOTSTRAP_DRAWS,
        "seed": SEED,
        "inputs": {
            relative: expected
            for relative, expected in PINS.values()
        },
        "script_sha256": sha256(Path(__file__)),
        "limitations": [
            "Approximate developmental stage harmonization",
            "Brain regions are not anatomically identical",
            "Overlapping cohorts are not independent",
            "Cross-study donor independence not established",
            "Distributed counts differ in processing",
            "Stage and source are partly confounded",
            "No pooled cross-study estimate",
            "Bootstrap intervals are exploratory",
            "No statistical or causal inference",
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
