from pathlib import Path
from datetime import datetime, timezone
import argparse
import json

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from step04a2_cross_atlas_development import require, sha256

PARENT = Path("results/step04c1/20261228T010059283392Z")

PINS = {
    "nurd_donor_panel.tsv":
        "4b3b0e612018359145fc348f4791ddbb7"
        "816be0526485579886e51f98672d72a",
    "nurd_panel_contrasts.tsv":
        "f329c206ee294f59253e12518ce7c4389"
        "b35d16cf5aa2517a8a3cd9bb05fcaea",
    "gatad2b_gatad2a_contrasts.tsv":
        "6c3d29d68baeaddd7df5845a7edd9c47d"
        "310edb53d86c66f911dbb30c174f83b",
    "primary_BA_contrasts.tsv":
        "f4dcf64ec801706b91fe93c522c162309"
        "ad1d339e40a79c3cd6468ea6cdd89b2",
    "paired_neuronal_BA_contrasts.tsv":
        "bd7b628c8fd0dc49c288099179050cc7"
        "d98cef0ec904a3c452235716150239ee",
    "primary_paired_neuronal_BA.tsv":
        "8baf8361c53f524e0e980be5a6ce7c14"
        "b7a942da6b7485a63c4780d991a67491",
}

PANEL = [
    "GATAD2B", "GATAD2A",
    "CHD3", "CHD4",
    "MBD2", "MBD3",
    "HDAC1", "HDAC2",
    "MTA1", "MTA2", "MTA3",
    "RBBP4", "RBBP7",
]

PRIMARY = [
    ("Velmeshev", "FC_source:Velmeshev"),
    ("Wang", "PFC"),
    ("Wang", "V1"),
    ("Zhu", "ALL"),
]

THRESHOLDS = [10, 30, 50, 100]

TOL = 1e-10


def build_log_expression(table):
    keys = [
        "dataset", "cohort", "donor",
        "source_stage", "stage", "group", "nuclei",
    ]

    selected = table[
        table["gene"].isin(["GATAD2A", "GATAD2B"])
    ]

    require(
        not selected.duplicated(keys + ["gene"]).any(),
        "Duplicate A/B expression rows",
    )

    wide = selected.pivot(
        index=keys,
        columns="gene",
        values="cpm",
    ).reset_index()

    require(
        wide[["GATAD2A", "GATAD2B"]].notna().all().all(),
        "Incomplete A/B expression pairs",
    )

    valid = (
        (wide["GATAD2A"] > 0)
        & (wide["GATAD2B"] > 0)
    )

    wide["defined"] = valid

    for gene, column in [
        ("GATAD2A", "log_A"),
        ("GATAD2B", "log_B"),
    ]:
        wide[column] = np.nan

        wide.loc[valid, column] = np.log2(
            wide.loc[valid, gene]
        )

    wide["log_BA"] = wide["log_B"] - wide["log_A"]

    return wide


def decomposition(a, b, col_a, col_b):
    if len(a) < 2 or len(b) < 2:
        return {
            "status": "COVERAGE_HOLD",
        }

    delta_a = float(
        b[col_a].mean() - a[col_a].mean()
    )

    delta_b = float(
        b[col_b].mean() - a[col_b].mean()
    )

    ratio_delta = float(
        (b[col_b] - b[col_a]).mean()
        - (a[col_b] - a[col_a]).mean()
    )

    residual = ratio_delta - (delta_b - delta_a)

    require(
        abs(residual) <= TOL,
        "Log-ratio decomposition identity",
    )

    return {
        "status": "DESCRIPTIVE_ONLY",
        "delta_log2_A": delta_a,
        "delta_log2_B": delta_b,
        "delta_log2_BA": ratio_delta,
        "component_B": delta_b,
        "component_minus_A": -delta_a,
        "identity_residual": residual,
    }


def decompose_groups(wide):
    results = []

    for (dataset, cohort, group), rows in wide.groupby(
        ["dataset", "cohort", "group"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[
                (rows["nuclei"] >= threshold)
                & rows["defined"]
            ]

            a = eligible[eligible["stage"] == "fetal"]
            b = eligible[eligible["stage"] == "infant"]

            item = {
                "dataset": dataset,
                "cohort": cohort,
                "group": group,
                "min_nuclei": threshold,
                "n_fetal": len(a),
                "n_infant": len(b),
                "primary": (
                    (dataset, cohort) in PRIMARY
                    and threshold == 50
                ),
            }

            item.update(
                decomposition(a, b, "log_A", "log_B")
            )

            results.append(item)

    return pd.DataFrame(results)


def decompose_paired(wide):
    keys = [
        "dataset", "cohort", "donor",
        "source_stage", "stage",
    ]

    en = wide[wide["group"] == "EN"]
    inh = wide[wide["group"] == "IN"]

    pairs = en.merge(
        inh,
        on=keys,
        how="inner",
        suffixes=("_EN", "_IN"),
        validate="one_to_one",
    )

    pairs["diff_A"] = (
        pairs["log_A_IN"] - pairs["log_A_EN"]
    )

    pairs["diff_B"] = (
        pairs["log_B_IN"] - pairs["log_B_EN"]
    )

    pairs["defined"] = (
        pairs["defined_EN"] & pairs["defined_IN"]
    )

    result = []

    for (dataset, cohort), rows in pairs.groupby(
        ["dataset", "cohort"], sort=True
    ):
        for threshold in THRESHOLDS:
            eligible = rows[
                rows["defined"]
                & (rows["nuclei_EN"] >= threshold)
                & (rows["nuclei_IN"] >= threshold)
            ]

            a = eligible[eligible["stage"] == "fetal"]
            b = eligible[eligible["stage"] == "infant"]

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
            }

            item.update(
                decomposition(a, b, "diff_A", "diff_B")
            )

            result.append(item)

    return pd.DataFrame(result)


def replay_check(observed, reference, keys):
    require(
        not observed.duplicated(keys).any(),
        "Duplicate decomposition keys",
    )

    require(
        not reference.duplicated(keys).any(),
        "Duplicate reference keys",
    )

    joined = observed.merge(
        reference[
            keys + [
                "n_fetal", "n_infant", "delta", "status",
            ]
        ],
        on=keys,
        how="outer",
        suffixes=("", "_reference"),
        indicator=True,
        validate="one_to_one",
    )

    require(
        joined["_merge"].eq("both").all(),
        "Reference inventory mismatch",
    )

    for field in ["n_fetal", "n_infant"]:
        require(
            joined[field].eq(
                joined[field + "_reference"]
            ).all(),
            "Donor count mismatch",
        )

    valid = joined["status"].eq("DESCRIPTIVE_ONLY")
    reference_valid = joined[
        "status_reference"
    ].eq("DESCRIPTIVE_ONLY")

    require(
        valid.eq(reference_valid).all(),
        "Eligibility disagreement",
    )

    difference = np.abs(
        joined.loc[valid, "delta_log2_BA"]
        - joined.loc[valid, "delta"]
    )

    require(
        (difference <= TOL).all(),
        "Frozen B/A contrast mismatch",
    )

    return {
        "rows": len(joined),
        "eligible": int(valid.sum()),
        "holds": int((~valid).sum()),
        "maximum_error": (
            float(difference.max())
            if len(difference) else None
        ),
    }


def plot_heatmap(panel, out):
    labels = []
    values = []
    stability = []

    for dataset, cohort in PRIMARY:
        for group in ["ALL", "EN", "IN"]:
            rows = panel[
                (panel["dataset"] == dataset)
                & (panel["cohort"] == cohort)
                & (panel["group"] == group)
                & (panel["min_nuclei"] == 50)
            ].set_index("gene").reindex(PANEL)

            labels.append(f"{dataset} | {cohort} | {group}")

            values.append(
                rows["log2_ratio"].to_numpy(dtype=float)
            )

            stability.append(
                rows["deletion_sign_stable"]
                .eq(True)
                .to_numpy()
            )

    matrix = np.asarray(values)
    stable = np.asarray(stability)

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#dedede")

    fig, ax = plt.subplots(figsize=(13, 7.5))

    image = ax.imshow(
        np.ma.masked_invalid(matrix),
        cmap=cmap,
        vmin=-2,
        vmax=2,
        aspect="auto",
    )

    ax.set_xticks(
        range(len(PANEL)),
        PANEL,
        rotation=45,
        ha="right",
    )

    ax.set_yticks(range(len(labels)), labels)

    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]

            if not np.isfinite(value):
                continue

            flag = "*" if stable[i, j] else ""

            ax.text(
                j, i,
                f"{value:.2f}{flag}",
                ha="center",
                va="center",
                fontsize=7.5,
                color=(
                    "white" if abs(value) >= 1.2
                    else "black"
                ),
            )

    fig.colorbar(
        image,
        ax=ax,
        label="log2(infant / fetal mean CPM)",
        extend="both",
    )

    ax.set_title("NuRD-related gene developmental expression")

    fig.text(
        0.5, 0.01,
        "* Direction stable under donor deletion; "
        "gray: insufficient or undefined. "
        "Asterisks are not p-values.",
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(rect=(0, 0.05, 1, 1))

    names = [
        "Fig04C_NuRD_panel_heatmap.pdf",
        "Fig04C_NuRD_panel_heatmap.png",
    ]

    for name in names:
        fig.savefig(out / name, dpi=300)

    plt.close(fig)

    return names


def plot_components(primary, out, name):
    table = primary.reset_index(drop=True)

    fig, ax = plt.subplots(
        figsize=(10, max(4, 0.6 * len(table) + 2))
    )

    labels = []

    for i, row in table.iterrows():
        label = f'{row["dataset"]} | {row["cohort"]}'

        if "group" in table.columns:
            label += f' | {row["group"]}'

        labels.append(label)

        if row["status"] != "DESCRIPTIVE_ONLY":
            ax.text(
                0, i, "HOLD",
                fontsize=9, va="center", ha="center"
            )
            continue

        ax.barh(
            i - 0.14,
            row["component_B"],
            height=0.24,
            color="#4c78a8",
        )

        ax.barh(
            i + 0.14,
            row["component_minus_A"],
            height=0.24,
            color="#e19b51",
        )

        ax.scatter(
            row["delta_log2_BA"],
            i,
            marker="D",
            color="black",
            s=35,
            zorder=3,
        )

    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    ax.legend(
        handles=[
            Patch(color="#4c78a8", label="GATAD2B component"),
            Patch(color="#e19b51", label="-GATAD2A component"),
            Line2D(
                [0], [0],
                marker="D", color="black",
                linestyle="none",
                label="Total log2(B/A) change",
            ),
        ],
        loc="best",
        fontsize=8,
    )

    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.axvline(0, linestyle="--", color="black", linewidth=1)
    ax.grid(axis="x", alpha=0.2)
    ax.set_xlabel("Log2 change or component")
    ax.set_title("GATAD2B/GATAD2A expression-ratio decomposition")

    fig.tight_layout()

    names = [
        name + ".pdf",
        name + ".png",
    ]

    for filename in names:
        fig.savefig(out / filename, dpi=300)

    plt.close(fig)

    return names


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    print("=== INPUT PINS ===")

    frames = {}

    for name, expected in PINS.items():
        path = root / PARENT / name

        require(
            sha256(path) == expected,
            "Parent pin mismatch: " + name,
        )

        frames[name] = pd.read_csv(
            path, sep="\t", dtype={"donor": str}
        )

        print(name, "PASS")

    table = frames["nurd_donor_panel.tsv"]

    require(len(table) == 11739, "Donor panel row count")

    wide = build_log_expression(table)

    require(len(wide) == 903, "A/B donor ratio inventory")

    groups = decompose_groups(wide)
    paired = decompose_paired(wide)

    print("=== GROUP DECOMPOSITION RECONCILIATION ===")

    group_audit = replay_check(
        groups,
        frames["gatad2b_gatad2a_contrasts.tsv"],
        ["dataset", "cohort", "group", "min_nuclei"],
    )

    print(json.dumps(group_audit, indent=2))

    print("=== PAIRED DECOMPOSITION RECONCILIATION ===")

    paired_audit = replay_check(
        paired,
        frames["paired_neuronal_BA_contrasts.tsv"],
        ["dataset", "cohort", "min_nuclei_per_group"],
    )

    print(json.dumps(paired_audit, indent=2))

    primary_groups = groups[groups["primary"]].copy()
    primary_paired = paired[paired["primary"]].copy()

    print("=== GATAD2B AND GATAD2A COMPONENTS ===")
    print(primary_groups.to_string(index=False))

    print("=== NEURONAL DIFFERENTIAL COMPONENTS ===")
    print(primary_paired.to_string(index=False))

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04c2" / stamp
    out.mkdir(parents=True, exist_ok=False)

    tables = {
        "donor_log_expression.tsv": wide,
        "BA_group_decomposition.tsv": groups,
        "BA_paired_decomposition.tsv": paired,
        "primary_BA_group_decomposition.tsv": primary_groups,
        "primary_BA_paired_decomposition.tsv": primary_paired,
    }

    for name, frame in tables.items():
        frame.to_csv(
            out / name,
            sep="\t",
            index=False,
            mode="x",
        )

    figures = plot_heatmap(
        frames["nurd_panel_contrasts.tsv"], out
    )

    figures += plot_components(
        primary_groups,
        out,
        "Fig04C_BA_group_components",
    )

    figures += plot_components(
        primary_paired,
        out,
        "Fig04C_BA_paired_components",
    )

    summary = {
        "status": "STEP04C2_RATIO_DECOMPOSITION_PASS",
        "group_audit": group_audit,
        "paired_audit": paired_audit,
        "primary_group_rows": len(primary_groups),
        "primary_paired_rows": len(primary_paired),
        "coverage_holds_preserved": True,
        "inputs": {
            str(PARENT / name): digest
            for name, digest in PINS.items()
        },
        "script_sha256": sha256(Path(__file__)),
        "outputs": {
            name: sha256(out / name)
            for name in [*tables, *figures]
        },
    }

    with (out / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2)

    print(json.dumps(summary, indent=2))
    print("OUTPUT:", out)
    print(summary["status"])


if __name__ == "__main__":
    main()
