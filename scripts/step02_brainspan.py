#!/usr/bin/env python3
"""Pinned BrainSpan bulk gene expression analysis; donor-region is the unit."""
import argparse, csv, hashlib, io, json, math, pathlib, re, statistics, sys, zipfile
from collections import defaultdict
from datetime import datetime, timezone
from step01_regions import acquire, sha256

ROOT = pathlib.Path(__file__).resolve().parents[1]
STAGES = ("8–13 pcw", "14–26 pcw", "27+ pcw", "<1 yr", "1–<12 yr", "12–<18 yr", "18+ yr")


def age_info(age):
    m = re.fullmatch(r"(\d+) (pcw|mos|yrs)", age)
    if not m:
        raise ValueError(f"Unrecognized age: {age!r}")
    a, unit = int(m[1]), m[2]
    if unit == "pcw":
        if not 8 <= a <= 42:
            raise ValueError(f"Unexpected prenatal age: {age}")
        return "prenatal", float(a), STAGES[0 if a <= 13 else 1 if a <= 26 else 2]
    y = a/12 if unit == "mos" else float(a)
    return "postnatal", y, STAGES[3 if y < 1 else 4 if y < 12 else 5 if y < 18 else 6]


def read_metadata(z, name, fields, key):
    with z.open(name) as f:
        reader = csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig", newline=""))
        if reader.fieldnames != fields:
            raise ValueError(f"Unexpected schema {name}: {reader.fieldnames}")
        rows = list(reader)
    for i, r in enumerate(rows, 1):
        if None in r or any(r[k] is None for k in fields) or r[key] != str(i):
            raise ValueError(f"Invalid ordered {key}: {r}")
    return rows


def extract(path, config):
    with zipfile.ZipFile(path) as z:
        required = {"rows_metadata.csv","columns_metadata.csv","expression_matrix.csv","readme.txt"}
        if set(z.namelist()) != required or len(z.namelist()) != len(required):
            raise ValueError("Unexpected ZIP members")
        if "RPKM" not in z.read("readme.txt").decode("utf-8"):
            raise ValueError("Source readme does not confirm RPKM")
        genes = read_metadata(z,"rows_metadata.csv",
                              ["row_num","gene_id","ensembl_gene_id","gene_symbol","entrez_id"],"row_num")
        cols = read_metadata(z,"columns_metadata.csv",
                             ["column_num","donor_id","donor_name","age","gender","structure_id","structure_acronym","structure_name"],"column_num")
        matches = [r for r in genes if r["ensembl_gene_id"] == config["gene"]]
        if len(matches) != 1:
            raise ValueError("Expected exactly one Ensembl gene row")
        gene = matches[0]
        if gene["gene_symbol"] != config["symbol"] or gene["entrez_id"] != config["entrez_id"]:
            raise ValueError("Gene identity conflict")
        donors, regions, acronym = {}, {}, {}
        for r in cols:
            if any(not r[k].strip() for k in r) or r["gender"] not in ("M","F"):
                raise ValueError("Incomplete sample metadata")
            d = (r["donor_name"],r["age"],r["gender"])
            reg = (r["structure_acronym"],r["structure_name"])
            if donors.setdefault(r["donor_id"],d) != d or regions.setdefault(r["structure_id"],reg) != reg or acronym.setdefault(reg[0],r["structure_id"]) != r["structure_id"]:
                raise ValueError("Inconsistent donor/region metadata")
            age_info(r["age"])
        counts = dict(genes=len(genes),samples=len(cols),donors=len(donors),regions=len(regions),
                      ages=len({r["age"] for r in cols}))
        if counts != config["expected"]:
            raise ValueError(f"Cohort changed: {counts} != {config['expected']}")
        values = None
        # Stream the whole 183 MB matrix: verify row order and width for every row.
        with z.open("expression_matrix.csv") as f:
            rd = csv.reader(io.TextIOWrapper(f, encoding="utf-8-sig", newline=""))
            n = 0
            for n,row in enumerate(rd,1):
                if n > len(genes) or len(row) != len(cols)+1 or row[0] != str(n):
                    raise ValueError(f"Matrix row index/width mismatch at row {n}")
                if row[0] == gene["row_num"]:
                    values = [float(x) for x in row[1:]]
                    if any(not math.isfinite(x) or x < 0 for x in values):
                        raise ValueError("Nonfinite or negative target expression")
            if n != len(genes) or values is None:
                raise ValueError("Incomplete matrix or missing target row")
        samples = []
        for r,v in zip(cols,values,strict=True):
            period,age,stage = age_info(r["age"])
            samples.append({**r,"period":period,"age_value":age,
                            "age_unit":"pcw" if period=="prenatal" else "years",
                            "stage":stage,"ensembl_gene_id":gene["ensembl_gene_id"],"RPKM":v})
    return samples, gene, counts


def collapse(samples):
    groups = defaultdict(list)
    for r in samples:
        groups[(r["donor_id"],r["structure_id"])].append(r)
    result = []
    for g in groups.values():
        r = dict(g[0])
        r.pop("column_num")
        r["RPKM"] = statistics.median(x["RPKM"] for x in g)
        r["n_samples"] = len(g)
        r["source_columns"] = ",".join(x["column_num"] for x in g)
        result.append(r)
    return result


def describe(values):
    q = statistics.quantiles(values,n=4,method="inclusive") if len(values)>1 else [None]*3
    return {"n_donors":len(values),"median_RPKM":statistics.median(values),
            "q1_RPKM":q[0],"q3_RPKM":q[2],"min_RPKM":min(values),"max_RPKM":max(values)}


def summarize(rows, grouping):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in grouping)].append(r)
    result = []
    for key,g in sorted(groups.items()):
        if len({x["donor_id"] for x in g}) != len(g):
            raise ValueError("Repeated donor within analytical stratum")
        result.append({**dict(zip(grouping,key)),**describe([x["RPKM"] for x in g])})
    return result


def contrasts(rows):
    groups=defaultdict(list)
    for r in rows:
        groups[r["structure_acronym"]].append(r)
    out=[]
    for region,g in sorted(groups.items()):
        a=[r["RPKM"] for r in g if r["period"]=="prenatal"]
        b=[r["RPKM"] for r in g if r["period"]=="postnatal"]
        eligible=len(a)>=3 and len(b)>=3
        ma=statistics.median(a) if a else None
        mb=statistics.median(b) if b else None
        out.append({"structure_acronym":region,"n_prenatal":len(a),"n_postnatal":len(b),
                    "prenatal_median_RPKM":ma,"postnatal_median_RPKM":mb,
                    "post_minus_pre_RPKM":mb-ma if eligible else None,
                    "post_over_pre_ratio":mb/ma if eligible and ma>0 else None,
                    "status":"DESCRIPTIVE_ONLY" if eligible else "INSUFFICIENT_DONORS"})
    return out


def donor_sensitivity(rows):
    # Remove one prenatal AND one postnatal donor, in all region-specific pairs.
    # This is a deterministic influence check, not a confidence interval.
    groups=defaultdict(list)
    for r in rows:
        groups[r["structure_acronym"]].append(r)
    out=[]
    for region,g in sorted(groups.items()):
        a=[r["RPKM"] for r in g if r["period"]=="prenatal"]
        b=[r["RPKM"] for r in g if r["period"]=="postnatal"]
        diffs=[]
        if len(a)>=3 and len(b)>=3:
            aa=[statistics.median(a[:i]+a[i+1:]) for i in range(len(a))]
            bb=[statistics.median(b[:i]+b[i+1:]) for i in range(len(b))]
            diffs=[y-x for x in aa for y in bb]
        out.append({"structure_acronym":region,"n_prenatal":len(a),"n_postnatal":len(b),
                    "deletion_pairs":len(diffs),"min_post_minus_pre":min(diffs) if diffs else None,
                    "max_post_minus_pre":max(diffs) if diffs else None,
                    "all_deletions_post_lower":all(d<0 for d in diffs) if diffs else None})
    return out


def write_tsv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def figures(dest, rows, summaries, contrast):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    regions=sorted({r["structure_acronym"] for r in rows})
    def save(fig,name):
        fig.savefig(dest/(name+".pdf"),bbox_inches="tight")
        fig.savefig(dest/(name+".png"),dpi=180,bbox_inches="tight")
        plt.close(fig)
    # Display every region; equal-width columns are age categories, not elapsed time.
    fig,axes=plt.subplots(math.ceil(len(regions)/4),4,figsize=(16,3.3*math.ceil(len(regions)/4)),sharex=True,sharey=True,layout="constrained")
    for ax,reg in zip(axes.flat,regions):
        g=[r for r in rows if r["structure_acronym"]==reg]
        for i,stage in enumerate(STAGES):
            vals=[r["RPKM"] for r in g if r["stage"]==stage]
            if vals:
                ax.scatter([i+(j-(len(vals)-1)/2)*.035 for j in range(len(vals))],vals,s=14,alpha=.65,color="#287785")
                ax.plot([i-.18,i+.18],[statistics.median(vals)]*2,color="#b14e30",lw=2)
        ax.set_title(reg)
        ax.set_xticks(range(len(STAGES)),STAGES,rotation=45,ha="right",fontsize=8)
        ax.grid(axis="y",alpha=.2)
    for i,ax in enumerate(axes.flat):
        if i>=len(regions):ax.axis("off")
        elif i+4>=len(regions):ax.tick_params(axis="x",labelbottom=True)
    fig.supylabel("GATAD2B RPKM (one point per donor-region)")
    fig.suptitle("BrainSpan cross-sectional developmental expression — all sampled regions\nAge categories; orange = donor median; blanks = not sampled")
    save(fig,"Fig02A_donor_region_stage")
    # Exact age within two independent time scales; points only, no spurious trajectories.
    selected=[r for r in ("DFC","HIP","CBC","STR","AMY","MD") if r in regions] or regions[:6]
    fig,axes=plt.subplots(len(selected),2,figsize=(11,2.4*len(selected)),sharex="col",sharey="row",squeeze=False,layout="constrained")
    for i,reg in enumerate(selected):
        for j,period in enumerate(("prenatal","postnatal")):
            ax=axes[i,j]
            g=[r for r in rows if r["structure_acronym"]==reg and r["period"]==period]
            ax.scatter([r["age_value"] for r in g],[r["RPKM"] for r in g],s=22,color="#287785",alpha=.75)
            ax.set_ylabel(reg+" / RPKM")
            ax.grid(alpha=.2)
            if i==0: ax.set_title(period.title())
    axes[-1,0].set_xlabel("Postconceptional weeks (pcw)")
    axes[-1,1].set_xlabel("Postnatal years")
    fig.suptitle("Exact reported ages — selected anatomical regions (cross-sectional donors)")
    save(fig,"Fig02B_exact_age")
    lookup={(r["structure_acronym"],r["stage"]):r for r in summaries}
    mat=np.full((len(regions),len(STAGES)),np.nan)
    count=np.zeros(mat.shape,dtype=int)
    for i,reg in enumerate(regions):
        for j,st in enumerate(STAGES):
            r=lookup.get((reg,st))
            if r:
                mat[i,j]=r["median_RPKM"]
                count[i,j]=r["n_donors"]
    fig,ax=plt.subplots(figsize=(10,12),layout="constrained")
    cmap=plt.get_cmap("viridis").copy();cmap.set_bad("#eeeeee")
    im=ax.imshow(np.ma.masked_invalid(mat),aspect="auto",cmap=cmap)
    ax.set_xticks(range(len(STAGES)),STAGES,rotation=35,ha="right")
    ax.set_yticks(range(len(regions)),regions)
    for i,j in np.ndindex(mat.shape):
        if count[i,j]:
            ax.text(j,i,str(count[i,j]),ha="center",va="center",fontsize=8,color="white" if sum(c*w for c,w in zip(cmap(im.norm(mat[i,j]))[:3],(.2126,.7152,.0722)))<.5 else "black")
    fig.colorbar(im,ax=ax,label="Median RPKM")
    ax.set_title("Region × age category median RPKM\nCell labels = donor count; gray = not sampled")
    save(fig,"Fig02C_stage_coverage")
    eligible=sorted([r for r in contrast if r["status"]=="DESCRIPTIVE_ONLY"],key=lambda r:r["post_minus_pre_RPKM"])
    if eligible:
        fig,ax=plt.subplots(figsize=(9,7),layout="constrained")
        y=list(range(len(eligible)))
        for i,r in enumerate(eligible):
            a,b=r["prenatal_median_RPKM"],r["postnatal_median_RPKM"]
            ax.plot([a,b],[i,i],color="#999999",lw=1.5)
        ax.scatter([r["prenatal_median_RPKM"] for r in eligible],y,label="Prenatal",color="#b14e30")
        ax.scatter([r["postnatal_median_RPKM"] for r in eligible],y,label="Postnatal",color="#287785")
        ax.set_yticks(y,[f'{r["structure_acronym"]} ({r["n_prenatal"]}/{r["n_postnatal"]})' for r in eligible])
        ax.set_xlabel("Median RPKM")
        ax.legend()
        ax.set_title("Within-region prenatal/postnatal comparison\nDescriptive only; labels = prenatal/postnatal donor counts")
        save(fig,"Fig02D_period_contrast")


def run(root,download=False,plots=True):
    config_path=root/"config/brainspan.json"
    config=json.loads(config_path.read_text())
    raw=root/"data/raw/brainspan";raw.mkdir(parents=True,exist_ok=True)
    path=acquire(config,raw,download)
    h=sha256(path)
    if h != config["sha256"]:raise ValueError(f"Archive SHA256 mismatch: {h}")
    samples,gene,counts=extract(path,config)
    if sha256(path)!=h:raise RuntimeError("Input changed during extraction")
    rows=collapse(samples)
    stages=summarize(rows,("structure_acronym","stage"))
    ages=summarize(rows,("structure_acronym","period","age","age_value"))
    contrast=contrasts(rows)
    sensitivity=donor_sensitivity(rows)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/"results/step02"/stamp;dest.mkdir(parents=True,exist_ok=False)
    for name,table in [("sample_expression",samples),("donor_region_expression",rows),("region_stage_summary",stages),("region_age_summary",ages),("region_period_contrast",contrast),("region_donor_sensitivity",sensitivity)]:
        write_tsv(dest/(name+".tsv"),table)
    if plots:figures(dest,rows,stages,contrast)
    import matplotlib
    summary={"status":"STEP02_DESCRIPTIVE_PASS" if plots else "STEP02_EXTRACTION_ONLY",
             "utc":stamp,"source":config,"source_bytes":path.stat().st_size,"source_sha256":h,
             "source_config_sha256":sha256(config_path),"script_sha256":sha256(pathlib.Path(__file__)),
             "acquire_script_sha256":sha256(pathlib.Path(__file__).with_name("step01_regions.py")),
             "python":sys.version,"matplotlib":matplotlib.__version__,"gene_row":gene,"counts":counts,
             "donor_region_rows":len(rows),"collapsed_extra_samples":len(samples)-len(rows),
             "stage_donors":{s:len({r["donor_id"] for r in rows if r["stage"]==s}) for s in STAGES},
             "prenatal_donors":len({r["donor_id"] for r in rows if r["period"]=="prenatal"}),
             "postnatal_donors":len({r["donor_id"] for r in rows if r["period"]=="postnatal"}),
             "contrast_eligible_regions":sum(r["status"]=="DESCRIPTIVE_ONLY" for r in contrast),
             "postnatal_lower_regions":sum(r["status"]=="DESCRIPTIVE_ONLY" and r["post_minus_pre_RPKM"]<0 for r in contrast),
             "sensitivity_all_deletions_post_lower_regions":sum(r["all_deletions_post_lower"] is True for r in sensitivity),
             "sensitivity_deletion_pairs":sum(r["deletion_pairs"] for r in sensitivity),
             "limitations":"Cross-sectional donors; stage bins analyst-defined; missing regions not imputed; no inference or cross-dataset RPKM/nTPM comparison.",
             "outputs":{p.name:sha256(p) for p in sorted(dest.iterdir())}}
    (dest/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n")
    with zipfile.ZipFile(dest/"evidence.zip","x",compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(dest.iterdir()):
            if p.name!="evidence.zip":z.write(p,p.name)
    print(json.dumps(summary,ensure_ascii=False,indent=2))
    print("EVIDENCE:",dest/"evidence.zip")
    return dest


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--root",type=pathlib.Path,default=ROOT)
    ap.add_argument("--download",action="store_true");args=ap.parse_args()
    run(args.root.resolve(),args.download)
