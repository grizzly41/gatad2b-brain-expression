import hashlib
import json
import zipfile
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]

I2=ROOT/"results/step03i2/20261227T122841580992Z"
I3=ROOT/"results/step03i3/20261227T125808649698Z"
I4=ROOT/"results/step03i4/20261227T130227153301Z"

PINS={

    I2/"summary.json":
        "d9600ad753f262353881d800fbca997c2897f74cabd2bb8950e713d3907287e7",

    I3/"donor_pseudobulk_panel.tsv":
        "3d4e380bd326141bc08f18deacad0ff72b5834ee2d138c559950c861748ac0a3",

    I3/"paired_region_panel.tsv":
        "1a5de269e3841ac7ab7d9a6f594fe73a3e56f9ca6266add113f0da5476ceac71",

    I4/"primary_panel_contrasts.tsv":
        "c658089528aca4cccb398ae0118033951e760fab66892a482690dc225268af1f",

    I4/"gatad2b_sensitivity.tsv":
        "78ee5f1617799d6935550ec6429dc3d7161fd579087b7818203ce8aa9c4fe53f",

    I4/"gatad2b_gatad2a_ratio.tsv":
        "2d1492d2b19ea9aa248b36684c6e595dac1a1c634c64af4692c10f17f1639f1c",

    I4/"direct_IN_EN_contrast.tsv":
        "0e93d5f083f2ae9819b8e969075a2d3cca7922a25010728f58fbc1c481812a6c",

    I4/"paired_region_statistics.tsv":
        "3310bddfdb48ecb135996a050fee2cba61060a0bcffa8077d781b1b3392293e2",

    ROOT/"scripts/step03i2_wang_extract.py":
        "550c95288808c7b7cd312957df0cdeea2f5617b3f42e8d4e988bc85100a8c202",

    ROOT/"scripts/step03i3_wang_pseudobulk.py":
        "8aaadef5af7c1de964b1e277ff6c29df1b2faa64d88830c31ad12b339963414a",

    ROOT/"scripts/step03i4_wang_statistics.py":
        "5926677b7004967473037f43ce3294efd3ce69cda01a2f94883f47160694667d",

    ROOT/"data/raw/cellxgene/wang2025_a4310202.h5ad":
        "6d7b039bf95853abf022b2672d118dd39f111825ac35228acf0e1c2bdd36f970"
}

def sha256(path):

    with path.open("rb") as f:
        return hashlib.file_digest(
            f,"sha256"
        ).hexdigest()


def main():

    print("=== FORMAL INPUT PINS ===")

    verified={}

    for path,expected in PINS.items():

        assert sha256(path)==expected,path

        verified[str(path.relative_to(ROOT))]=expected

        print(path.name,"PASS")

    print("\n=== PARENT OUTPUT REPLAY ===")

    for directory in (I2,I3,I4):

        summary=json.loads(
            (directory/"summary.json").read_text()
        )

        for name,expected in summary["outputs"].items():

            p=directory/name

            assert sha256(p)==expected,p

            verified[str(p.relative_to(ROOT))]=expected

        verified[
            str(
                (directory/"summary.json")
                .relative_to(ROOT)
            )
        ]=sha256(directory/"summary.json")

    print("PARENT OUTPUT REPLAY PASS")

    primary=pd.read_csv(
        I4/"primary_panel_contrasts.tsv",
        sep="\t"
    )

    sensitivity=pd.read_csv(
        I4/"gatad2b_sensitivity.tsv",
        sep="\t"
    )

    ratio=pd.read_csv(
        I4/"gatad2b_gatad2a_ratio.tsv",
        sep="\t"
    )

    interaction=pd.read_csv(
        I4/"direct_IN_EN_contrast.tsv",
        sep="\t"
    )

    paired=pd.read_csv(
        I4/"paired_region_statistics.tsv",
        sep="\t"
    )

    assert len(primary)==156
    assert len(sensitivity)==624
    assert len(ratio)==12
    assert len(interaction)==4
    assert len(paired)==156

    print("\n=== GATAD2A / GATAD2B INDIVIDUAL EFFECTS ===")

    genes=primary[
        primary["gene"].isin(["GATAD2A","GATAD2B"])
        &(primary["contrast"]=="Second_vs_Infancy")
    ].copy()

    genes["ratio_b_over_a"]=(
        genes["mean_b"]/genes["mean_a"]
    )

    print(genes[[
        "region","cell_type","gene",
        "mean_a","mean_b","ratio_b_over_a",
        "deletion_direction_stable"
    ]].to_string(index=False))

    print("\n=== GATAD2B SENSITIVITY REVIEW ===")

    review=sensitivity[
        (sensitivity["contrast"]=="Second_vs_Infancy")
        &sensitivity["region"].isin(["PFC","V1"])
    ].copy()

    review["negative"]=(
        review["delta_b_minus_a"]<0
    )

    review["eligible"]=(
        review["n_a"].ge(2)
        &review["n_b"].ge(2)
    )

    for keys,sub in review.groupby(
        ["region","cell_type","metric"],
        observed=True
    ):

        print(
            *keys,
            "eligible=",int(sub["eligible"].sum()),
            "negative=",int(
                (sub["eligible"]&sub["negative"]).sum()
            ),
            "stable=",int(
                sub["deletion_direction_stable"]
                .eq(True).sum()
            )
        )

    print("\n=== MULTIPLICITY REVIEW ===")

    for name,table,column in [

        ("postnatal",primary,
         "holm_p_postnatal_panel"),

        ("paired_region",paired,
         "holm_p_paired_panel")

    ]:

        target=table[
            (table["gene"]=="GATAD2B")
            &table[column].notna()
        ]

        print(
            name,
            "GATAD2B tests=",len(target),
            "Holm p<0.05=",
            int((target[column]<.05).sum())
        )

    print("\n=== FIGURE GENERATION ===")

    stamp=datetime.now(timezone.utc).strftime(
        "%Y%m%dT%H%M%S%fZ"
    )

    out=ROOT/"results/step03i5"/stamp
    out.mkdir(parents=True,exist_ok=False)

    stages=pd.read_csv(
        I3/"gatad2b_stage_summary.tsv",
        sep="\t"
    )

    order=[
        "Second_trimester",
        "Third_trimester",
        "Infancy",
        "Adolescence"
    ]

    cell_types=[
        "ALL",
        "Glutamatergic neuron",
        "GABAergic neuron"
    ]

    colors={
        "ALL":"#777777",
        "Glutamatergic neuron":"#168579",
        "GABAergic neuron":"#527CB1"
    }

    fig,axes=plt.subplots(
        1,2,figsize=(10,4.5),
        sharey=True,
        constrained_layout=True
    )

    for ax,region in zip(axes,["PFC","V1"]):

        for cell_type in cell_types:

            x=[]
            y=[]

            for i,stage in enumerate(order):

                hit=stages[
                    (stages["region"]==region)
                    &(stages["stage"]==stage)
                    &(stages["cell_type"]==cell_type)
                    &(stages["donors"]>=2)
                ]

                if len(hit)==1:

                    r=hit.iloc[0]

                    x.append(i)
                    y.append(r["mean_CPM"])

                    ax.vlines(
                        i,r["min_CPM"],r["max_CPM"],
                        color=colors[cell_type],
                        alpha=.4
                    )

            ax.plot(
                x,y,marker="o",
                color=colors[cell_type],
                label=cell_type
            )

        ax.set_title(region)

        ax.set_xticks(range(4))
        ax.set_xticklabels(
            ["2nd trimester","3rd trimester",
             "Infancy","Adolescence"],
            rotation=35,ha="right"
        )

        ax.set_ylim(bottom=0)
        ax.grid(axis="y",alpha=.2)

    axes[0].set_ylabel("Donor mean GATAD2B CPM")
    axes[1].legend(frameon=False,fontsize=8)

    for ext in ["pdf","png"]:

        fig.savefig(
            out/f"Fig03I_A_development.{ext}",
            dpi=300
        )

    plt.close(fig)

    fig,axes=plt.subplots(
        1,3,figsize=(13,4.5),
        constrained_layout=True
    )

    a=primary[
        (primary["gene"]=="GATAD2B")
        &(primary["contrast"]=="Second_vs_Infancy")
    ]

    b=ratio[
        (ratio["contrast"]=="Second_vs_Infancy")
        &(ratio["cell_type"]!="ALL")
    ]

    c=interaction[
        interaction["contrast"]=="Second_vs_Infancy"
    ]

    for ax,table,title,xlabel in [

        (
            axes[0],a,
            "GATAD2B",
            "Infancy minus prenatal CPM"
        ),

        (
            axes[1],b,
            "Paralog expression ratio",
            "Change in log2(B/A)"
        ),

        (
            axes[2],c,
            "Neuronal group ratio",
            "Change in log2(IN/EN)"
        )

    ]:

        labels=[]

        for i,(_,r) in enumerate(table.iterrows()):

            label=r["region"]

            if "cell_type" in r.index:
                label+=" "+str(r["cell_type"])

            labels.append(label)

            d=r["delta_b_minus_a"]

            ax.hlines(
                i,
                r["bootstrap_low"],
                r["bootstrap_high"],
                color="#527CB1",
                linewidth=2
            )

            ax.scatter(
                d,i,color="#168579",zorder=3
            )

        ax.axvline(
            0,color="black",
            linestyle="--",
            linewidth=.8
        )

        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels,fontsize=8)
        ax.invert_yaxis()
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.grid(axis="x",alpha=.15)

    for ext in ["pdf","png"]:

        fig.savefig(
            out/f"Fig03I_B_effect_sizes.{ext}",
            dpi=300
        )

    plt.close(fig)

    genes.to_csv(
        out/"gatad2a_gatad2b_review.tsv",
        sep="\t",index=False
    )

    review.to_csv(
        out/"threshold_metric_review.tsv",
        sep="\t",index=False
    )

    print("\n=== FREEZE MANIFEST ===")

    scripts=[
        "step03i1b_wang.py",
        "step03i2_wang_extract.py",
        "step03i3_wang_pseudobulk.py",
        "step03i4_wang_statistics.py",
        "step03i5_wang_freeze.py"
    ]

    manifest={

        "status":
            "STEP03I_EXPLORATORY_RESULTS_FREEZE_PASS",

        "dataset":
            "Wang et al. Nature 2025",

        "nuclei":232328,
        "donors":27,
        "samples":38,
        "genes":13,

        "verified_inputs":verified,

        "scripts":{
            name:sha256(ROOT/"scripts"/name)
            for name in scripts
        },

        "outputs":{
            p.name:sha256(p)
            for p in out.iterdir()
            if p.is_file()
        },

        "not_certified":[
            "Uncorrected UMI source origin",
            "Cross-study donor independence",
            "Unconfounded prenatal developmental effects",
            "Protein-level paralog compensation"
        ]

    }

    freeze=out/"freeze_manifest.json"

    freeze.write_text(
        json.dumps(manifest,indent=2)+"\n"
    )

    evidence=out/"evidence.zip"

    with zipfile.ZipFile(
        evidence,"x",
        compression=zipfile.ZIP_DEFLATED
    ) as z:

        for p in sorted(out.iterdir()):

            if p!=evidence and p.is_file():
                z.write(p,p.name)

        for p in sorted(I4.iterdir()):

            if p.is_file():
                z.write(
                    p,"step03i4/"+p.name
                )

        z.write(
            I3/"gatad2b_stage_summary.tsv",
            "step03i3/gatad2b_stage_summary.tsv"
        )

    with zipfile.ZipFile(evidence) as z:
        assert z.testzip() is None

    print("FREEZE MANIFEST:",freeze)
    print("FREEZE SHA256:",sha256(freeze))
    print("EVIDENCE:",evidence)
    print("EVIDENCE SHA256:",sha256(evidence))
    print(manifest["status"])


if __name__=="__main__":
    main()
