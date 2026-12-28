from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import zipfile
import subprocess

import pandas as pd


BASELINE = "e77a71c7777f0c466c328c4d5e407f272b0c41ad"

STEPS = {
    "step04a2": {
        "run": "20261228T004258240654Z",
        "status": "STEP04A2_CROSS_ATLAS_DESCRIPTIVE_PASS",
        "script": "step04a2_cross_atlas_development.py",
        "script_sha256":
            "618e8a0b1d3c9c56e3ff4f9db962b50e"
            "b2f47e04924714e16b83682e6d03e109",
        "anchor": "primary_developmental_contrasts.tsv",
        "anchor_sha256":
            "6be48214e0f27ee62fe6d2a552017ac1e"
            "2b75ae860a2a0abf97e0cd9b4665ed5",
    },
    "step04b1": {
        "run": "20261228T005632637031Z",
        "status": "STEP04B1_PASS_WITH_COVERAGE_HOLDS",
        "script": "step04b1_paired_neuronal_development.py",
        "script_sha256":
            "306ca335c1e3195cf7a3b1136dab50d75"
            "99fe542ce1656269702b6d5d3ffb544",
        "anchor": "primary_neuronal_contrasts.tsv",
        "anchor_sha256":
            "0f0f9813e21470bb8cca826c13bae1dd8"
            "193537be4f999a7b5295232c464f043",
    },
    "step04c1": {
        "run": "20261228T010059283392Z",
        "status": "STEP04C1_PASS_WITH_COVERAGE_HOLDS",
        "script": "step04c1_nurd_development.py",
        "script_sha256":
            "ea48e0cbeb216f706c3f72f84b7226677"
            "a01951473c5e58778bc2c71e2a3362d",
        "anchor": "primary_paired_neuronal_BA.tsv",
        "anchor_sha256":
            "8baf8361c53f524e0e980be5a6ce7c14"
            "b7a942da6b7485a63c4780d991a67491",
    },
    "step04c2": {
        "run": "20261228T010400364595Z",
        "status": "STEP04C2_RATIO_DECOMPOSITION_PASS",
        "script": "step04c2_nurd_ratio_decomposition.py",
        "script_sha256":
            "f4a9268062865b49339bc8f6db6fbb8c6"
            "9af7f7f1de16a4a333e5d6c6e777ff1",
        "anchor": "primary_BA_paired_decomposition.tsv",
        "anchor_sha256":
            "67e5509d0f578cdcd96c130749b0cc06"
            "a25dd467ae2e5635b6dc82db365464ed",
    },
    "step04d1": {
        "run": "20261228T010640177335Z",
        "status": "STEP04D1_ROBUSTNESS_EVALUATION_COMPLETE",
        "script": "step04d1_final_robustness.py",
        "script_sha256":
            "0229378cdd905b743a8af910cff6487e78"
            "a42a0b9b0e5562f32cdcbbc6a25b22",
        "anchor": "primary_claim_inventory.tsv",
        "anchor_sha256":
            "9aabe99835d91896bd76de7a9b9168308"
            "f21af37206bb8a6bc9e306b166440f4",
    },
}

# Aggregate-only evidence archive. Raw matrices and
# donor-level tables are not included.
EVIDENCE_FILES = {
    "step04a2": {
        "primary_developmental_contrasts.tsv",
        "all_developmental_contrasts.tsv",
        "stage_coverage.tsv",
    },
    "step04b1": {
        "primary_neuronal_contrasts.tsv",
        "neuronal_contrasts.tsv",
        "paired_donor_coverage.tsv",
    },
    "step04c1": {
        "nurd_panel_contrasts.tsv",
        "primary_BA_contrasts.tsv",
        "gatad2b_gatad2a_contrasts.tsv",
        "primary_paired_neuronal_BA.tsv",
        "paired_neuronal_BA_contrasts.tsv",
    },
    "step04c2": {
        "primary_BA_group_decomposition.tsv",
        "primary_BA_paired_decomposition.tsv",
        "BA_group_decomposition.tsv",
        "BA_paired_decomposition.tsv",
    },
    "step04d1": {
        "primary_claim_inventory.tsv",
        "threshold_robustness.tsv",
        "wang_common_donor_sensitivity.tsv",
        "velmeshev_source_sensitivity.tsv",
        "equal_source_sensitivity.tsv",
        "mean_median_sensitivity.tsv",
    },
}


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


def verify_claims(path):
    table = pd.read_csv(path, sep="\t")

    require(len(table) == 26, "Primary claim inventory")

    require(
        int(table["direction"].eq("HOLD").sum()) == 3,
        "Coverage HOLD count",
    )

    fetal = table[
        table["claim"] == "GATAD2B_fetal_to_infant"
    ]

    require(
        len(fetal) == 6
        and fetal["direction"].eq("NEGATIVE").all(),
        "Developmental contrast inventory",
    )

    stable = (
        fetal["deletion_stable"]
        .astype(str).str.lower().eq("true")
    )

    require(stable.all(), "Developmental stability")

    ratio = table[
        table["claim"] == "GATAD2B_GATAD2A_cell_group_ratio"
    ]

    en = ratio[
        (ratio["group"] == "EN")
        & (ratio["direction"] != "HOLD")
    ]

    inh = ratio[ratio["group"] == "IN"]

    require(
        len(en) == 3
        and en["direction"].eq("POSITIVE").all(),
        "EN B/A result mismatch",
    )

    require(
        len(inh) == 4
        and inh["direction"].eq("NEGATIVE").all(),
        "IN B/A result mismatch",
    )

    paired = table[
        table["claim"] == "GATAD2B_GATAD2A_paired_IN_EN"
    ]

    eligible = paired[paired["direction"] != "HOLD"]

    require(
        len(eligible) == 3
        and eligible["direction"].eq("NEGATIVE").all(),
        "Paired B/A result mismatch",
    )

    print("PRIMARY SCIENTIFIC CLAIMS REPLAY PASS")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()

    root = args.root.resolve()

    observed_head = subprocess.check_output(
        ["git", "rev-parse", "HEAD"],
        cwd=root,
        text=True,
    ).strip()

    require(observed_head == BASELINE, "Git baseline")

    inventory = {}
    payload = {}
    output_count = 0

    for step, config in STEPS.items():
        directory = (
            root / "results" / step / config["run"]
        )

        script = root / "scripts" / config["script"]

        require(
            sha256(script) == config["script_sha256"],
            "Source pin mismatch: " + step,
        )

        summary_path = directory / "summary.json"
        summary = json.loads(summary_path.read_text())

        require(
            summary["status"] == config["status"],
            "Unexpected status: " + step,
        )

        require(
            summary["script_sha256"]
            == config["script_sha256"],
            "Summary/source mismatch: " + step,
        )

        require(
            summary["outputs"][config["anchor"]]
            == config["anchor_sha256"],
            "Anchor mismatch: " + step,
        )

        verified = {}

        for name, expected in summary["outputs"].items():
            require(
                Path(name).name == name,
                "Unexpected output path",
            )

            path = directory / name

            require(
                sha256(path) == expected,
                f"Output mismatch: {step}/{name}",
            )

            relative = str(path.relative_to(root))

            verified[relative] = expected
            output_count += 1

            if (
                name in EVIDENCE_FILES[step]
                or name.endswith((".pdf", ".png"))
            ):
                payload[f"{step}/{name}"] = path

        missing = (
            EVIDENCE_FILES[step] - set(summary["outputs"])
        )

        require(not missing, "Missing evidence files")

        for relative, expected in summary["inputs"].items():
            require(
                sha256(root / relative) == expected,
                "Upstream input mismatch: " + relative,
            )

        payload[f"{step}/summary.json"] = summary_path

        inventory[step] = {
            "status": summary["status"],
            "summary_path": str(summary_path.relative_to(root)),
            "summary_sha256": sha256(summary_path),
            "script": str(script.relative_to(root)),
            "script_sha256": sha256(script),
            "inputs": summary["inputs"],
            "outputs": verified,
        }

        print(step, "PASS", len(verified), "outputs")

    claims_path = (
        root / "results" / "step04d1"
        / STEPS["step04d1"]["run"]
        / "primary_claim_inventory.tsv"
    )

    verify_claims(claims_path)

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = root / "results" / "step04e" / stamp
    out.mkdir(parents=True, exist_ok=False)

    manifest = {
        "status": "STEP04E_DESCRIPTIVE_SCIENCE_FREEZE_PASS",
        "git_parent": BASELINE,
        "verified_stages": len(inventory),
        "verified_outputs": output_count,
        "primary_claim_rows": 26,
        "coverage_holds": 3,
        "individual_donor_independence":
            "NOT_CERTIFIED_ACROSS_STUDIES",
        "inference": "EXPLORATORY_DESCRIPTIVE",
        "stages": inventory,
        "evidence_payloads": {
            name: sha256(path)
            for name, path in sorted(payload.items())
        },
        "freeze_script_sha256": sha256(Path(__file__)),
    }

    manifest_path = out / "freeze_manifest.json"

    with manifest_path.open("x") as stream:
        json.dump(manifest, stream, indent=2)

    archive = out / "evidence.zip"

    with zipfile.ZipFile(
        archive, mode="x",
        compression=zipfile.ZIP_DEFLATED,
    ) as z:
        z.write(manifest_path, "freeze_manifest.json")

        for name, path in sorted(payload.items()):
            z.write(path, name)

    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None, "ZIP integrity")

        for name, expected in manifest[
            "evidence_payloads"
        ].items():
            require(
                hashlib.sha256(z.read(name)).hexdigest()
                == expected,
                "Evidence payload mismatch: " + name,
            )

    config = {
        "role": "Historical integration provenance",
        "git_parent": BASELINE,
        "stages": STEPS,
        "primary_minimum_nuclei": 50,
        "sensitivity_minimum_nuclei": [10, 30, 50, 100],
        "primary_claim_rows": 26,
        "coverage_holds": 3,
        "pooled_cross_study_estimate": False,
        "causal_inference": False,
    }

    config_path = root / "config/step04_integration.json"

    if config_path.exists():
        require(
            json.loads(config_path.read_text()) == config,
            "Existing configuration differs",
        )
    else:
        with config_path.open("x") as stream:
            json.dump(config, stream, indent=2)

    print("VERIFIED STAGES:", len(inventory))
    print("VERIFIED OUTPUTS:", output_count)
    print("EVIDENCE PAYLOADS:", len(payload))
    print("FREEZE:", manifest_path)
    print("FREEZE SHA256:", sha256(manifest_path))
    print("EVIDENCE:", archive)
    print("EVIDENCE SHA256:", sha256(archive))
    print(manifest["status"])


if __name__ == "__main__":
    main()
