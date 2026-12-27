"""Descriptive donor-level pseudobulk from pinned STEP03D cell counts."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import statistics
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

STAGES = ("2nd trimester", "3rd trimester", "0-1 years", "1-2 years",
          "2-4 years", "4-10 years", "10-20 years", "Adult")
COHORTS = ("all_regions", "FC_all_sources", "FC_Velmeshev")
THRESHOLDS = (30, 50, 100)
PARENT_SHA = "96a8b7484ed16717727a349120bfe6a2bcae8f07bd17e5966b5650139072a08a"
META_SHA = "dae25e8fd27c327707eae88a7d4c4aae54d704cd3a8ee13d07c356e89978c18b"


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def cohorts(region, source):
    out = ["all_regions"]
    if region == "FC":
        out.append("FC_all_sources")
        if source == "Velmeshev":
            out.append("FC_Velmeshev")
    return out


def accumulate(cell_rows, meta_rows, genes):
    """Atomic donor/lineage/region/source/chemistry stratum; all cells retained."""
    strata = {}
    donor_info = {}
    sample_info = {}
    ids = set()
    totals = [0] * (2 + 2 * len(genes))
    source_donors = defaultdict(set)
    for c, m in itertools.zip_longest(cell_rows, meta_rows):
        need(c is not None and m is not None, "cell/metadata length mismatch")
        cell = c["Cell_ID"]
        need(cell and cell == m["Cell_ID"] and cell not in ids, "cell identity/order")
        ids.add(cell)
        donor, sample, stage, sex = (m[k] for k in ("Individual", "Sample", "Age_Range", "Sex"))
        lineage, region, source, chemistry = (m[k] for k in ("Lineage", "Region_Broad", "Dataset", "Chemistry"))
        for x in (donor, sample, stage, sex, lineage, region, source, chemistry, m["Age"], m["Age_(days)"]):
            need(x.strip().lower() not in ("", "na", "n/a", "nan", "unknown", "none", "null"), "missing grouping metadata")
        need(stage in STAGES, "unrecognized author age range")
        attr = (stage, sex, m["Age"], m["Age_(days)"])
        need(donor_info.setdefault(donor, attr) == attr, "donor age/stage/sex conflict")
        need(sample_info.setdefault(sample, donor) == donor, "sample donor conflict")
        source_donors[source].add(donor)
        lib = int(c["total_umi"])
        panel = [int(c[g]) for g in genes]
        need(lib > 0 and min(panel) >= 0 and sum(panel) <= lib, "invalid cell counts")
        values = [1, lib, *panel, *[int(v > 0) for v in panel]]
        key = (donor, stage, sex, lineage, region, source, chemistry)
        agg = strata.setdefault(key, [0] * len(values))
        for i, v in enumerate(values):
            agg[i] += v
            totals[i] += v
    return strata, totals, donor_info, sample_info, source_donors


def collapse(strata):
    out = {}
    for (donor, stage, sex, lineage, region, source, chemistry), values in strata.items():
        for cohort in cohorts(region, source):
            key = (cohort, donor, stage, sex, lineage)
            agg = out.setdefault(key, [0] * len(values))
            for i, v in enumerate(values):
                agg[i] += v
    return out


def stage_rows(donors, genes):
    groups = defaultdict(list)
    for (cohort, donor, stage, sex, lineage), values in donors.items():
        groups[(cohort, stage, lineage)].append(values)
    for (cohort, stage, lineage), values in sorted(groups.items(), key=lambda kv: (
            COHORTS.index(kv[0][0]), STAGES.index(kv[0][1]), kv[0][2])):
        for threshold in THRESHOLDS:
            eligible = [v for v in values if v[0] >= threshold]
            for j, gene in enumerate(genes):
                cpms = [v[2+j] / v[1] * 1e6 for v in eligible]
                detection = [v[2+len(genes)+j] / v[0] for v in eligible]
                q = statistics.quantiles(cpms, n=4, method="inclusive") if len(cpms) >= 2 else ["", "", ""]
                yield [cohort, stage, lineage, threshold, gene, len(values), len(eligible),
                       sum(v[0] for v in eligible), sum(v[1] for v in eligible),
                       statistics.median(cpms) if cpms else "", q[0], q[2],
                       statistics.median(detection) if detection else "",
                       "DESCRIPTIVE" if len(cpms) >= 3 else "SPARSE"]


def write_tsv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def run(root, parent):
    sfile = parent / "summary.json"
    cellfile = parent / "cell_counts.tsv.gz"
    meta = root / "data/raw/ucsc/velmeshev2023/pre-postnatal-cortex/all/rna/meta.tsv"
    need(sha(sfile) == PARENT_SHA, "STEP03D summary pin")
    s = json.loads(sfile.read_text())
    need(s["status"] == "STEP03D_EXTRACTION_PASS", "parent status")
    need(sha(cellfile) == s["outputs"]["cell_counts.tsv.gz"], "cell counts pin")
    need(sha(meta) == META_SHA, "metadata pin")
    genes = list(s["panel"])
    need(len(genes) == 13 and genes[0] == "GATAD2B" and not s["absent_panel_genes"], "panel mismatch")
    with gzip.open(cellfile, "rt", newline="", encoding="utf-8") as cf, meta.open(newline="", encoding="utf-8") as mf:
        cr, mr = csv.DictReader(cf, delimiter="\t"), csv.DictReader(mf, delimiter="\t")
        need(cr.fieldnames == ["Cell_ID", "total_umi", *genes], "cell count header")
        strata, totals, donor_info, samples, source_donors = accumulate(cr, mr, genes)
    need(totals[:2] == [s["nuclei"], s["total_umi"]], "parent cell/UMI mismatch")
    for j, g in enumerate(genes):
        need(totals[2+j] == s["panel"][g]["sum_umi"] and
             totals[2+len(genes)+j] == s["panel"][g]["positive_nuclei"], "panel reconciliation")
    need(len(donor_info) == 106 and len(samples) == 169, "donor/sample reconciliation")
    donors = collapse(strata)
    full = [v for k, v in donors.items() if k[0] == "all_regions"]
    need([sum(v[i] for v in full) for i in range(len(totals))] == totals, "collapse reconciliation")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = root / "results/step03e" / stamp
    out.mkdir(parents=True, exist_ok=False)
    columns = ["n_nuclei", "total_umi", *[g+"_umi" for g in genes], *[g+"_positive" for g in genes]]
    write_tsv(out / "donor_atomic_strata.tsv",
              ["donor", "age_range", "sex", "lineage", "region_broad", "dataset", "chemistry", *columns],
              [(*k, *v) for k, v in sorted(strata.items())])
    write_tsv(out / "donor_lineage_pseudobulk.tsv",
              ["cohort", "donor", "age_range", "sex", "lineage", *columns, *[g+"_CPM" for g in genes]],
              [(*k, *v, *[v[2+j]/v[1]*1e6 for j in range(len(genes))]) for k, v in sorted(donors.items())])
    write_tsv(out / "stage_lineage_summary.tsv",
              ["cohort", "age_range", "lineage", "min_nuclei", "gene", "donors_all", "donors_eligible",
               "nuclei_eligible", "total_umi_eligible", "median_donor_CPM", "Q1_CPM", "Q3_CPM",
               "median_donor_detection_fraction", "status"], stage_rows(donors, genes))
    coverage = []
    for cohort in COHORTS:
        local = [(k, v) for k, v in donors.items() if k[0] == cohort]
        coverage.append({"cohort": cohort, "nuclei": sum(v[0] for k,v in local),
                         "donors": len({k[1] for k,v in local}),
                         "donor_stage_counts": dict(Counter(donor_info[d][0] for d in {k[1] for k,v in local})),
                         "donor_lineage_groups": len(local)})
    overlap = {a+" | "+b: len(source_donors[a] & source_donors[b])
               for a,b in itertools.combinations(sorted(source_donors), 2)}
    summary = {"status": "STEP03E_DESCRIPTIVE_PSEUDOBULK_PASS", "parent_summary_sha256": PARENT_SHA,
               "script_sha256": sha(Path(__file__)), "meta_sha256": META_SHA,
               "nuclei": totals[0], "donors": len(donor_info), "samples": len(samples),
               "atomic_strata": len(strata), "coverage": coverage, "thresholds": THRESHOLDS,
               "source_donor_counts": {k: len(v) for k,v in source_donors.items()},
               "source_donor_overlap": overlap, "all_donor_age_stage_sex_conflicts": 0,
               "limitations": "Author age bins retained. FC is the source Region_Broad category, not a matched DFC region. ALL/FC mix studies and chemistries; FC_Velmeshev is sensitivity only. OUT retained as source label, not biological class. Thresholds are analyst-defined coverage diagnostics; CPM not comparable to BrainSpan RPKM. No inferential tests. Herring is included in this atlas and not an independent replication.",
               "outputs": {p.name: sha(p) for p in sorted(out.glob("*.tsv"))}}
    (out / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    with zipfile.ZipFile(out / "evidence.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for name in ("summary.json", "stage_lineage_summary.tsv"):
            z.write(out / name, name)
    print(json.dumps(summary, indent=2))
    print("EVIDENCE:", out / "evidence.zip")
    print("STEP03E DESCRIPTIVE PSEUDOBULK PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--parent", type=Path, required=True)
    args = parser.parse_args()
    run(args.root.resolve(), args.parent.resolve())
