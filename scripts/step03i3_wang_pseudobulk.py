import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

PARENT = (
    ROOT / "results/step03i2/"
    "20261227T122841580992Z"
)

PINS = {
    "cell_counts.tsv.gz":
        "c170ed92654cc172061f21eddc1071c63636989a86d63d104e398b61d77a2bda",

    "panel_summary.tsv":
        "a99219466ff4fb57e339c36bc68b075c450df5f7d6a4e9d9f781d766b64798e0",

    "sample_metadata.tsv":
        "c4420e80582bf21810a5df005dedfd0bcbb20b1c36dc4d9f9230c7f07d469932"
}

PANEL = [
    "GATAD2B","GATAD2A",
    "CHD3","CHD4",
    "MBD2","MBD3",
    "HDAC1","HDAC2",
    "MTA1","MTA2","MTA3",
    "RBBP4","RBBP7"
]

STAGES = [
    "First_trimester",
    "Second_trimester",
    "Third_trimester",
    "Infancy",
    "Adolescence"
]

AGE = "Estimated_postconceptional_age_in_days"

N = 232328

THRESHOLDS = [10,30,50,100]

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(
            f,"sha256"
        ).hexdigest()


def main():

    print("=== PARENT OUTPUT PINS ===")

    for name,expected in PINS.items():

        assert sha256(PARENT/name) == expected

        print(name,"PASS")

    parent_summary = json.loads(
        (PARENT/"summary.json").read_text()
    )

    assert parent_summary["numeric_qc"] == "PASS"

    print("\n=== CELL TABLE VALIDATION ===")

    df = pd.read_csv(
        PARENT/"cell_counts.tsv.gz",
        sep="\t",
        dtype={
            "Cell_ID":str,
            "donor_id":str,
            "Sample_ID":str
        }
    )

    assert len(df) == N
    assert df["Cell_ID"].is_unique
    assert df["donor_id"].nunique() == 27
    assert df["Sample_ID"].nunique() == 38

    assert set(df["Group"]) == set(STAGES)

    assert set(df["Region"]) == {
        "PFC","V1","General"
    }

    required = [
        "Cell_ID","donor_id","Sample_ID",
        "Group","Region",AGE,
        "Subclass","Type_updated",
        "matrix_total_count","nCount_RNA"
    ]+PANEL

    assert not df[required].isna().any().any()

    totals = df["matrix_total_count"].to_numpy(
        dtype=np.int64
    )

    metadata_totals = df["nCount_RNA"].to_numpy(
        dtype=np.int64
    )

    values = df[PANEL].to_numpy(
        dtype=np.int64
    )

    assert np.all(totals > 0)
    assert np.all(metadata_totals > 0)
    assert np.all(values >= 0)

    assert np.all(
        values.sum(axis=1) <= totals
    )

    assert int(totals.sum()) == 1552604196

    assert int(metadata_totals.sum()) == 1557106492

    print("CELL TABLE PASS")

    print("\n=== PANEL REPLAY ===")

    panel_summary = pd.read_csv(
        PARENT/"panel_summary.tsv",
        sep="\t"
    ).set_index("gene")

    for i,gene in enumerate(PANEL):

        assert int(values[:,i].sum()) == int(
            panel_summary.loc[gene,"count_sum"]
        )

        assert int(np.sum(values[:,i]>0)) == int(
            panel_summary.loc[
                gene,"positive_nuclei"
            ]
        )

    print("PANEL REPLAY PASS")

    print("\n=== SAMPLE METADATA REPLAY ===")

    sm = pd.read_csv(
        PARENT/"sample_metadata.tsv",
        sep="\t",
        dtype={
            "Sample_ID":str,
            "donor_id":str
        }
    )

    assert len(sm) == 38
    assert sm["Sample_ID"].is_unique

    lookup = sm.set_index("Sample_ID")

    assert set(lookup.index) == set(df["Sample_ID"])

    for sample,sub in df.groupby(
        "Sample_ID",
        observed=True
    ):

        record = lookup.loc[sample]

        assert len(sub) == int(record["nuclei"])

        for field in [
            "donor_id","Group","Region",AGE,"sex"
        ]:

            assert sub[field].nunique() == 1

            assert str(sub[field].iloc[0]) == str(
                record[field]
            )

    print("SAMPLE METADATA REPLAY PASS")

    print("\n=== DONOR METADATA ===")

    donor_meta = {}

    for donor,sub in df.groupby(
        "donor_id",observed=True
    ):

        for field in ["Group",AGE,"sex"]:
            assert sub[field].nunique() == 1

        donor_meta[donor] = {
            "stage":sub["Group"].iloc[0],
            "age_days":int(sub[AGE].iloc[0]),
            "sex":sub["sex"].iloc[0]
        }

    print("\n=== DONOR BY STAGE AND REGION ===")

    coverage = (
        df.groupby(
            ["Group","Region"],
            observed=True
        )
        .agg(
            donors=("donor_id","nunique"),
            samples=("Sample_ID","nunique"),
            nuclei=("Cell_ID","size")
        )
        .reset_index()
    )

    print(coverage.to_string(index=False))

    print("\n=== PSEUDOBULK AGGREGATION ===")

    rows = []

    def aggregate(
        scope,resolution,keys,indices
    ):

        indices = np.asarray(indices)

        if scope == "donor_all":
            donor = keys[0]
            region = "ALL_REGIONS"
        else:
            donor,region = keys[:2]

        cell_type = (
            "ALL"
            if resolution == "ALL"
            else keys[-1]
        )

        info = donor_meta[donor]

        count = values[indices,:]

        library = int(totals[indices].sum())

        library_meta = int(
            metadata_totals[indices].sum()
        )

        n = len(indices)

        gene_sums = count.sum(axis=0)

        positive = np.sum(
            count>0,axis=0
        )

        normalized = (
            count
            /totals[indices,None]
            *10000
        )

        mean_log = np.log1p(
            normalized
        ).mean(axis=0)

        for i,gene in enumerate(PANEL):

            rows.append({

                "scope":scope,
                "donor_id":donor,
                "stage":info["stage"],
                "age_days":info["age_days"],
                "sex":info["sex"],
                "region":region,
                "resolution":resolution,
                "cell_type":cell_type,
                "gene":gene,
                "nuclei":n,

                "samples":int(
                    df.iloc[indices][
                        "Sample_ID"
                    ].nunique()
                ),

                "count_sum":int(gene_sums[i]),
                "library_sum":library,
                "metadata_library_sum":library_meta,

                "positive_nuclei":int(positive[i]),

                "positive_fraction":
                    float(positive[i]/n),

                "mean_count":
                    float(gene_sums[i]/n),

                "matrix_CPM":
                    float(gene_sums[i]/library*1e6),

                "metadata_CPM":
                    float(gene_sums[i]/library_meta*1e6),

                "mean_log1p_CP10K":
                    float(mean_log[i])

            })

    for scope,base in [

        ("donor_all",["donor_id"]),
        ("donor_region",["donor_id","Region"])

    ]:

        for resolution in [
            "ALL","Subclass","Type_updated"
        ]:

            columns = list(base)

            if resolution != "ALL":
                columns.append(resolution)

            groups = df.groupby(
                columns,
                observed=True,
                sort=True
            ).indices

            assert sum(
                len(x) for x in groups.values()
            ) == N

            for keys,indices in groups.items():

                if not isinstance(keys,tuple):
                    keys = (keys,)

                aggregate(
                    scope,
                    resolution,
                    keys,
                    indices
                )

            print(
                scope,resolution,
                "groups=",len(groups)
            )

    result = pd.DataFrame(rows)

    assert not result.duplicated([
        "scope","donor_id","region",
        "resolution","cell_type","gene"
    ]).any()

    print("Aggregated rows:",len(result))

    print("\n=== AGGREGATION CONSERVATION ===")

    for scope in [
        "donor_all","donor_region"
    ]:

        for resolution in [
            "ALL","Subclass","Type_updated"
        ]:

            sub = result[
                (result["scope"]==scope)
                &(result["resolution"]==resolution)
            ]

            for gene in PANEL:

                gg = sub[sub["gene"]==gene]

                assert int(gg["nuclei"].sum()) == N

                assert int(gg["library_sum"].sum()) == (
                    1552604196
                )

                assert int(gg["count_sum"].sum()) == int(
                    panel_summary.loc[
                        gene,"count_sum"
                    ]
                )

    print("AGGREGATION CONSERVATION PASS")

    print("\n=== STAGE-CELLTYPE DONOR COVERAGE ===")

    primary = result[
        (result["scope"]=="donor_region")
        &(result["gene"]=="GATAD2B")
    ]

    coverage_rows = []

    for threshold in THRESHOLDS:

        selected = primary[
            primary["nuclei"]>=threshold
        ]

        for keys,sub in selected.groupby(
            [
                "stage","region",
                "resolution","cell_type"
            ],
            observed=True
        ):

            stage,region,resolution,cell_type = keys

            coverage_rows.append({

                "stage":stage,
                "region":region,
                "resolution":resolution,
                "cell_type":cell_type,
                "min_nuclei":threshold,
                "donors":len(sub),
                "nuclei":int(sub["nuclei"].sum())

            })

    coverage_table = pd.DataFrame(coverage_rows)

    print("\n=== GATAD2B REGION-STAGE RESULTS ===")

    main_rows = result[
        (result["scope"]=="donor_region")
        &(result["gene"]=="GATAD2B")
        &(result["nuclei"]>=50)
        &result["cell_type"].isin([
            "ALL",
            "Glutamatergic neuron",
            "GABAergic neuron"
        ])
    ]

    stage_summary = (
        main_rows.groupby(
            [
                "region","stage",
                "resolution","cell_type"
            ],
            observed=True
        )
        .agg(
            donors=("donor_id","nunique"),
            mean_CPM=("matrix_CPM","mean"),
            min_CPM=("matrix_CPM","min"),
            max_CPM=("matrix_CPM","max"),
            mean_detection=("positive_fraction","mean")
        )
        .reset_index()
    )

    print(stage_summary.to_string(index=False))

    print("\n=== PAIRED PFC-V1 DONORS ===")

    regional = result[
        (result["scope"]=="donor_region")
        &(result["region"].isin(["PFC","V1"]))
    ]

    pairs = []

    for keys,sub in regional.groupby(
        [
            "donor_id","stage","resolution",
            "cell_type","gene"
        ],
        observed=True
    ):

        if set(sub["region"]) != {"PFC","V1"}:
            continue

        donor,stage,resolution,cell_type,gene=keys

        lookup = sub.set_index("region")

        pfc = lookup.loc["PFC"]
        v1 = lookup.loc["V1"]

        for threshold in THRESHOLDS:

            if min(
                pfc["nuclei"],
                v1["nuclei"]
            )<threshold:
                continue

            pairs.append({

                "donor_id":donor,
                "stage":stage,
                "resolution":resolution,
                "cell_type":cell_type,
                "gene":gene,
                "min_nuclei":threshold,

                "PFC_nuclei":int(pfc["nuclei"]),
                "V1_nuclei":int(v1["nuclei"]),

                "PFC_CPM":float(pfc["matrix_CPM"]),
                "V1_CPM":float(v1["matrix_CPM"]),

                "PFC_minus_V1_CPM":float(
                    pfc["matrix_CPM"]-v1["matrix_CPM"]
                ),

                "PFC_minus_V1_detection":float(
                    pfc["positive_fraction"]
                    -v1["positive_fraction"]
                )

            })

    paired = pd.DataFrame(pairs)

    paired_main = paired[
        (paired["gene"]=="GATAD2B")
        &(paired["min_nuclei"]==50)
        &paired["cell_type"].isin([
            "ALL",
            "Glutamatergic neuron",
            "GABAergic neuron"
        ])
    ]

    print(paired_main.to_string(index=False))

    print("\n=== OUTPUT GENERATION ===")

    stamp = datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out = ROOT/"results/step03i3"/stamp

    out.mkdir(parents=True,exist_ok=False)

    tables = {

        "donor_pseudobulk_panel.tsv":result,

        "donor_coverage.tsv":coverage_table,

        "region_stage_coverage.tsv":coverage,

        "gatad2b_stage_summary.tsv":stage_summary,

        "paired_region_panel.tsv":paired

    }

    for name,table in tables.items():

        table.to_csv(
            out/name,
            sep="\t",
            index=False
        )

    summary = {

        "status":
            "STEP03I3_DONOR_PSEUDOBULK_DESCRIPTIVE_PASS",

        "parent_summary_sha256":
            sha256(PARENT/"summary.json"),

        "script_sha256":
            sha256(Path(__file__)),

        "nuclei":N,
        "donors":27,
        "samples":38,
        "genes":len(PANEL),

        "aggregation_rows":len(result),

        "paired_region_rows":len(paired),

        "primary_min_nuclei":50,

        "sensitivity_min_nuclei":THRESHOLDS,

        "raw_umi_origin_certified":False,

        "statistical_inference":"NOT_PERFORMED",

        "limitations":[
            "Donor is the biological replicate",
            "Regions differ in developmental coverage",
            "General region is not reassigned",
            "All-region summaries are exploratory",
            "Cross-study donor independence not certified"
        ],

        "outputs":{
            name:sha256(out/name)
            for name in tables
        }

    }

    (out/"summary.json").write_text(
        json.dumps(
            summary,indent=2
        )+"\n"
    )

    print(json.dumps(summary,indent=2))
    print("OUTPUT:",out)
    print(summary["status"])


if __name__=="__main__":
    main()
