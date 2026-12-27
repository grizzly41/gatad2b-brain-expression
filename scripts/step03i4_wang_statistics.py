import hashlib
import json
from itertools import combinations, product
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

PARENT = (
    ROOT/"results/step03i3/"
    "20261227T125808649698Z"
)

PINS = {
    "donor_pseudobulk_panel.tsv":
        "3d4e380bd326141bc08f18deacad0ff72b5834ee2d138c559950c861748ac0a3",

    "paired_region_panel.tsv":
        "1a5de269e3841ac7ab7d9a6f594fe73a3e56f9ca6266add113f0da5476ceac71"
}

GENE = "GATAD2B"

CELL_TYPES = [
    "ALL",
    "Glutamatergic neuron",
    "GABAergic neuron"
]

THRESHOLDS = [10,30,50,100]

METRICS = [
    "matrix_CPM",
    "metadata_CPM",
    "positive_fraction",
    "mean_log1p_CP10K"
]

DRAWS = 20000
SEED = 20261227

RNG = np.random.default_rng(SEED)

CONTRASTS = [
    ("Second_vs_Infancy",
     ["Second_trimester"],["Infancy"]),

    ("Infancy_vs_Adolescence",
     ["Infancy"],["Adolescence"]),

    ("Second_vs_Third",
     ["Second_trimester"],["Third_trimester"]),

    ("Third_vs_Infancy",
     ["Third_trimester"],["Infancy"]),

    ("Second_vs_Adolescence",
     ["Second_trimester"],["Adolescence"]),

    ("Prenatal_vs_Postnatal",
     ["First_trimester",
      "Second_trimester",
      "Third_trimester"],
     ["Infancy","Adolescence"])
]

def sha256(path):

    with path.open("rb") as f:
        return hashlib.file_digest(
            f,"sha256"
        ).hexdigest()


def donor_family(donor):

    for prefix in [
        "ARK","NIH","HDBR","GW"
    ]:

        if donor.startswith(prefix):
            return prefix

    return "OTHER"


def bootstrap_two(a,b):

    aa = RNG.choice(
        a,size=(DRAWS,len(a)),replace=True
    ).mean(axis=1)

    bb = RNG.choice(
        b,size=(DRAWS,len(b)),replace=True
    ).mean(axis=1)

    return np.quantile(
        bb-aa,[.025,.975]
    ).tolist()


def exact_permutation(a,b):

    values = np.concatenate([a,b])

    n = len(a)
    m = len(b)

    observed = abs(
        b.mean()-a.mean()
    )

    total = values.sum()

    extreme = 0
    tested = 0

    for indices in combinations(
        range(n+m),n
    ):

        selected = values[
            list(indices)
        ].sum()

        delta = (
            (total-selected)/m
            - selected/n
        )

        extreme += int(
            abs(delta)>=observed-1e-10
        )

        tested += 1

    return extreme/tested,tested


def deletion_range(a,b):

    results = []

    for i,j in product(
        [None]+list(range(len(a))),
        [None]+list(range(len(b)))
    ):

        if i is None and j is None:
            continue

        aa = a if i is None else np.delete(a,i)
        bb = b if j is None else np.delete(b,j)

        results.append(
            float(bb.mean()-aa.mean())
        )

    return min(results),max(results)


def describe(a,b,boot=False):

    a = np.asarray(a,dtype=float)
    b = np.asarray(b,dtype=float)

    assert min(len(a),len(b))>=2

    assert np.isfinite(a).all()
    assert np.isfinite(b).all()

    delta = float(b.mean()-a.mean())

    low,high = deletion_range(a,b)

    result = {
        "mean_a":float(a.mean()),
        "mean_b":float(b.mean()),
        "delta_b_minus_a":delta,

        "deletion_min":low,
        "deletion_max":high,

        "deletion_direction_stable":bool(
            (delta<0 and high<0)
            or (delta>0 and low>0)
        ),

        "bootstrap_low":None,
        "bootstrap_high":None
    }

    if boot:

        ci = bootstrap_two(a,b)

        result["bootstrap_low"] = ci[0]
        result["bootstrap_high"] = ci[1]

    return result


def holm(table,pcol,outcol):

    table[outcol] = np.nan

    valid = table[pcol].dropna().sort_values()

    m = len(valid)

    running = 0

    for rank,(idx,p) in enumerate(valid.items()):

        running = max(
            running,
            min(1.,float(p)*(m-rank))
        )

        table.loc[idx,outcol] = running


def stage_contrast(
    source,contrast,a_stages,b_stages,
    metric,threshold,boot=False,
    nominal_test=False
):

    a = source[
        source["stage"].isin(a_stages)
        &(source["nuclei"]>=threshold)
    ]

    b = source[
        source["stage"].isin(b_stages)
        &(source["nuclei"]>=threshold)
    ]

    assert a["donor_id"].is_unique
    assert b["donor_id"].is_unique

    assert not (
        set(a["donor_id"])
        &set(b["donor_id"])
    )

    fa = {
        donor_family(d)
        for d in a["donor_id"]
    }

    fb = {
        donor_family(d)
        for d in b["donor_id"]
    }

    result = {
        "contrast":contrast,
        "metric":metric,
        "min_nuclei":threshold,
        "n_a":len(a),
        "n_b":len(b),

        "family_a":",".join(sorted(fa)),
        "family_b":",".join(sorted(fb)),
        "family_overlap":",".join(sorted(fa&fb)),

        "nominal_p":None,
        "permutation_labels":None,
        "status":"NOT_ELIGIBLE"
    }

    if min(len(a),len(b))<2:
        return result

    av = a[metric].to_numpy(dtype=float)
    bv = b[metric].to_numpy(dtype=float)

    result.update(
        describe(av,bv,boot=boot)
    )

    result["status"] = "DESCRIPTIVE"

    if nominal_test:

        if fa==fb=={"NIH"}:

            p,n = exact_permutation(av,bv)

            result["nominal_p"] = p
            result["permutation_labels"] = n

            result["status"] = (
                "EXPLORATORY_NIH_LABEL_PERMUTATION"
            )

        else:

            result["status"] = (
                "DESCRIPTIVE_FAMILY_CONFOUNDING_HOLD"
            )

    return result


def main():

    print("=== INPUT PINS ===")

    for name,expected in PINS.items():

        assert sha256(PARENT/name)==expected,name

        print(name,"PASS")

    df = pd.read_csv(
        PARENT/"donor_pseudobulk_panel.tsv",
        sep="\t"
    )

    paired = pd.read_csv(
        PARENT/"paired_region_panel.tsv",
        sep="\t"
    )

    assert len(df)==37661
    assert len(paired)==13195

    assert len(set(df["donor_id"]))==27

    assert not df.duplicated([
        "scope","donor_id","region",
        "resolution","cell_type","gene"
    ]).any()

    assert np.isfinite(
        df[METRICS].to_numpy(dtype=float)
    ).all()

    regional = df[
        (df["scope"]=="donor_region")
        &df["cell_type"].isin(CELL_TYPES)
    ].copy()

    assert len(regional["gene"].unique())==13

    print("\n=== PRIMARY AND PANEL CONTRASTS ===")

    primary = []

    for keys,s in regional.groupby(
        [
            "region","resolution",
            "cell_type","gene"
        ],
        observed=True
    ):

        region,resolution,cell_type,gene=keys

        if region not in ("PFC","V1"):
            continue

        for contrast,sa,sb in CONTRASTS[:2]:

            result = stage_contrast(
                s,contrast,sa,sb,
                "matrix_CPM",50,
                boot=True,

                nominal_test=(
                    contrast==
                    "Infancy_vs_Adolescence"
                )
            )

            primary.append({
                "region":region,
                "resolution":resolution,
                "cell_type":cell_type,
                "gene":gene,
                **result
            })

    primary = pd.DataFrame(primary)

    holm(
        primary,
        "nominal_p",
        "holm_p_postnatal_panel"
    )

    print("\n=== GATAD2B THRESHOLD SENSITIVITY ===")

    sensitivity = []

    target = regional[
        regional["gene"]==GENE
    ]

    for keys,s in target.groupby(
        [
            "region","resolution","cell_type"
        ],
        observed=True
    ):

        region,resolution,cell_type=keys

        contrasts = list(CONTRASTS)

        if region=="General":

            contrasts = [
                (
                    "First_vs_Second",
                    ["First_trimester"],
                    ["Second_trimester"]
                )
            ]

        for threshold,metric,contrast in product(
            THRESHOLDS,METRICS,contrasts
        ):

            label,sa,sb=contrast

            result = stage_contrast(
                s,label,sa,sb,
                metric,threshold
            )

            sensitivity.append({
                "region":region,
                "resolution":resolution,
                "cell_type":cell_type,
                "gene":GENE,
                **result
            })

    sensitivity = pd.DataFrame(sensitivity)

    print("\n=== GATAD2B/GATAD2A PARALOG RATIO ===")

    para = regional[
        regional["gene"].isin([
            "GATAD2B","GATAD2A"
        ])
        &(regional["nuclei"]>=50)
        &regional["region"].isin(["PFC","V1"])
    ]

    para = para.pivot(
        index=[
            "donor_id","stage","region",
            "cell_type","nuclei"
        ],
        columns="gene",
        values="matrix_CPM"
    ).reset_index()

    ratio_effects = []

    for keys,s in para.groupby(
        ["region","cell_type"],
        observed=True
    ):

        region,cell_type=keys

        if (
            s[["GATAD2B","GATAD2A"]]
            .isna().any().any()
            or (
                s[["GATAD2B","GATAD2A"]]<=0
            ).any().any()
        ):

            print(
                region,cell_type,
                "PARALOG_RATIO_HOLD"
            )

            continue

        s=s.copy()

        s["log2_B_over_A"] = np.log2(
            s["GATAD2B"]/s["GATAD2A"]
        )

        for label,sa,sb in CONTRASTS[:2]:

            result = stage_contrast(
                s,label,sa,sb,
                "log2_B_over_A",50,
                boot=True
            )

            ratio_effects.append({
                "region":region,
                "cell_type":cell_type,
                **result
            })

    ratio_effects=pd.DataFrame(ratio_effects)

    print("\n=== DIRECT NEURONAL GROUP CONTRAST ===")

    neurons = target[
        target["cell_type"].isin([
            "Glutamatergic neuron",
            "GABAergic neuron"
        ])
        &(target["nuclei"]>=50)
        &target["region"].isin(["PFC","V1"])
    ]

    wide = neurons.pivot(
        index=["donor_id","stage","region"],
        columns="cell_type",
        values="matrix_CPM"
    ).reset_index()

    interactions = []

    for region,s in wide.groupby(
        "region",observed=True
    ):

        en="Glutamatergic neuron"
        inn="GABAergic neuron"

        incomplete = (
            s[[en,inn]].isna().any(axis=1)
        )

        print(
            region,
            "Incomplete EN/IN pairs:",
            int(incomplete.sum())
        )

        s=s.loc[~incomplete].copy()

        if (s[[en,inn]]<=0).any().any():
            print(region,"ZERO_RATIO_HOLD")
            continue

        s["nuclei"]=50

        s["log2_IN_over_EN"]=np.log2(
            s[inn]/s[en]
        )

        for label,sa,sb in CONTRASTS[:2]:

            result=stage_contrast(
                s,label,sa,sb,
                "log2_IN_over_EN",50,
                boot=True
            )

            interactions.append({
                "region":region,
                **result
            })

    interactions=pd.DataFrame(interactions)

    print("\n=== PAIRED REGION STATISTICS ===")

    pp=paired[
        paired["cell_type"].isin(CELL_TYPES)
    ]

    paired_stats=[]

    for keys,s in pp.groupby(
        [
            "resolution","cell_type",
            "gene","min_nuclei"
        ],
        observed=True
    ):

        resolution,cell_type,gene,threshold=keys

        assert s["donor_id"].is_unique

        x=s["PFC_minus_V1_CPM"].to_numpy(
            dtype=float
        )

        if len(x)<2:
            continue

        delta=float(x.mean())

        deletion=[
            float(np.delete(x,i).mean())
            for i in range(len(x))
        ]

        result={
            "resolution":resolution,
            "cell_type":cell_type,
            "gene":gene,
            "min_nuclei":int(threshold),
            "donor_pairs":len(x),
            "mean_PFC_minus_V1":delta,
            "V1_higher":int(np.sum(x<0)),
            "PFC_higher":int(np.sum(x>0)),
            "deletion_min":min(deletion),
            "deletion_max":max(deletion),
            "bootstrap_low":None,
            "bootstrap_high":None,
            "nominal_signflip_p":None
        }

        if int(threshold)==50:

            boot=RNG.choice(
                x,size=(DRAWS,len(x)),
                replace=True
            ).mean(axis=1)

            ci=np.quantile(
                boot,[.025,.975]
            )

            result["bootstrap_low"]=float(ci[0])
            result["bootstrap_high"]=float(ci[1])

            signs=np.asarray(
                list(product(
                    [-1,1],repeat=len(x)
                ))
            )

            null=(signs*x).mean(axis=1)

            result["nominal_signflip_p"]=float(
                np.mean(
                    np.abs(null)
                    >=abs(delta)-1e-10
                )
            )

        paired_stats.append(result)

    paired_stats=pd.DataFrame(paired_stats)

    holm(
        paired_stats,
        "nominal_signflip_p",
        "holm_p_paired_panel"
    )

    print("\n=== MAIN GATAD2B RESULTS ===")

    print(
        primary[
            primary["gene"]==GENE
        ].to_string(index=False)
    )

    print("\n=== PARALOG EFFECTS ===")
    print(ratio_effects.to_string(index=False))

    print("\n=== DIRECT IN/EN EFFECTS ===")
    print(interactions.to_string(index=False))

    print("\n=== PAIRED GATAD2B RESULTS ===")

    print(
        paired_stats[
            (paired_stats["gene"]==GENE)
            &(paired_stats["min_nuclei"]==50)
        ].to_string(index=False)
    )

    print("\n=== OUTPUT GENERATION ===")

    stamp=datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out=ROOT/"results/step03i4"/stamp
    out.mkdir(parents=True,exist_ok=False)

    tables={
        "primary_panel_contrasts.tsv":primary,
        "gatad2b_sensitivity.tsv":sensitivity,
        "gatad2b_gatad2a_ratio.tsv":ratio_effects,
        "direct_IN_EN_contrast.tsv":interactions,
        "paired_region_statistics.tsv":paired_stats
    }

    for name,table in tables.items():

        table.to_csv(
            out/name,
            sep="\t",
            index=False
        )

    summary={

        "status":
            "STEP03I4_EXPLORATORY_STATISTICS_PASS",

        "script_sha256":
            sha256(Path(__file__)),

        "parent_pins":PINS,

        "bootstrap_draws":DRAWS,
        "seed":SEED,

        "primary_rows":len(primary),
        "sensitivity_rows":len(sensitivity),
        "paralog_rows":len(ratio_effects),
        "direct_neuronal_rows":len(interactions),
        "paired_statistics_rows":len(paired_stats),

        "postnatal_nominal_tests":int(
            primary["nominal_p"].notna().sum()
        ),

        "paired_nominal_tests":int(
            paired_stats[
                "nominal_signflip_p"
            ].notna().sum()
        ),

        "limitations":[
            "Cross-sectional observational data",
            "Donor ID family is a proxy, not certified batch",
            "Prenatal versus postnatal confounding",
            "Bootstrap intervals are marginal descriptive intervals",
            "Nominal tests assume label or sign exchangeability",
            "No causal effect certification",
            "No zero-ratio pseudocount substitution"
        ],

        "outputs":{
            name:sha256(out/name)
            for name in tables
        }

    }

    (out/"summary.json").write_text(
        json.dumps(summary,indent=2)+"\n"
    )

    print(json.dumps(summary,indent=2))
    print("OUTPUT:",out)
    print(summary["status"])


if __name__=="__main__":
    main()
