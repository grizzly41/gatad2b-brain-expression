"""Exact descriptive donor-equal decomposition of captured RNA and detection."""
import argparse
import csv
import hashlib
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from step03e_pseudobulk import STAGES, COHORTS

PARENT_SHA = "6278bb6a1551b3e2e52b7eabc5adbf9fea1715d4647be1b4dc173ca6ffb99150"
GENES = ("GATAD2B", "GATAD2A", "CHD3", "CHD4", "MBD2", "MBD3",
         "HDAC1", "HDAC2", "MTA1", "MTA2", "MTA3", "RBBP4", "RBBP7")
LINEAGES = ("AST", "ExNeu", "GLIALPROG", "IN", "MG", "OL", "OPC", "OUT", "VASC")
CONTRASTS = {"prenatal_vs_postnatal": (STAGES[:2], STAGES[2:]),
             "second_trimester_vs_adult": ((STAGES[0],), (STAGES[-1],))}


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_tsv(p):
    with p.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write_tsv(p, header, rows):
    with p.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def assemble(rows):
    data, attributes, seen = {}, {}, set()
    for row in rows:
        cohort, donor, stage, sex, lineage = (row[k] for k in
            ("cohort", "donor", "age_range", "sex", "lineage"))
        need(cohort in COHORTS and stage in STAGES and lineage in LINEAGES and donor, "unknown key")
        key = (cohort, donor)
        need(attributes.setdefault(donor, (stage, sex)) == (stage, sex), "donor attributes")
        need((key, lineage) not in seen, "duplicate donor lineage")
        seen.add((key, lineage))
        n, lib = int(row["n_nuclei"]), int(row["total_umi"])
        umi = [int(row[g+"_umi"]) for g in GENES]
        positive = [int(row[g+"_positive"]) for g in GENES]
        need(n > 0 and lib >= n and min(umi) >= 0 and sum(umi) <= lib, "invalid UMI")
        need(all(0 <= k <= min(n, u) for k, u in zip(positive, umi)), "invalid detection")
        a = data.setdefault(key, np.zeros((len(LINEAGES), 2+2*len(GENES)), dtype=np.int64))
        a[LINEAGES.index(lineage)] = [n, lib, *umi, *positive]
    return data, attributes


def group_moments(a, metric, gene):
    # Each donor contributes unit total weight regardless of nuclei/UMI.
    j = GENES.index(gene)
    denom = 1 if metric == "UMI_CPM" else 0
    idx = 2+j if metric == "UMI_CPM" else 2+len(GENES)+j
    scale = 1e6 if metric == "UMI_CPM" else 100.0
    need(metric in ("UMI_CPM", "detection_pct"), "unknown metric")
    total = a[:, :, denom].sum(axis=1)
    need(np.all(total > 0), "empty donor")
    w = a[:, :, denom] / total[:, None]
    c = scale * a[:, :, idx] / total[:, None]
    return w.mean(axis=0), c.mean(axis=0)


def decompose(w0, c0, w1, c1):
    """B-A. Undefined group-lineage rates are not imputed; exclusive support is separate."""
    for w, c in ((w0,c0),(w1,c1)):
        need(np.all(np.isfinite(w)) and np.all(np.isfinite(c)) and np.all(w>=0)
             and np.all(c>=0) and np.isclose(w.sum(),1) and np.all(c[w==0]==0), "invalid moments")
    common = (w0>0)&(w1>0)
    r0 = np.divide(c0,w0,out=np.full_like(c0,np.nan,dtype=float),where=w0>0)
    r1 = np.divide(c1,w1,out=np.full_like(c1,np.nan,dtype=float),where=w1>0)
    composition = np.zeros_like(c0)
    within = np.zeros_like(c0)
    composition[common] = (w1[common]-w0[common])*(r0[common]+r1[common])/2
    within[common] = (w0[common]+w1[common])*(r1[common]-r0[common])/2
    support = np.where(common,0,c1-c0)
    delta = c1-c0
    need(np.allclose(composition+within+support,delta,atol=1e-9,rtol=1e-10), "closure")
    return r0,r1,composition,within,support,delta,common


def finite_or_blank(x):
    return float(x) if np.isfinite(x) else ""


def figures(out, stagefile, result):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = list(read_tsv(stagefile))
    for cohort in COHORTS:
        fig, axes = plt.subplots(2,4,figsize=(13,7),sharex=True)
        for ax, lin in zip(axes.flat,[k for k in LINEAGES if k!="OUT"]):
            by = {r["age_range"]:r for r in rows if r["cohort"]==cohort and
                  r["lineage"]==lin and r["gene"]=="GATAD2B" and r["min_nuclei"]=="50"}
            y = np.full(len(STAGES),np.nan)
            for i,stage in enumerate(STAGES):
                r=by.get(stage)
                if r is None or int(r["donors_eligible"])<3:
                    continue
                med,lo,hi=[float(r[k]) for k in ("median_donor_CPM","Q1_CPM","Q3_CPM")]
                y[i]=med
                ax.errorbar(i,med,yerr=[[med-lo],[hi-med]],fmt="o",color="#087e8b",capsize=3)
                ax.annotate(str(r["donors_eligible"]),(i,med),xytext=(0,7),
                            textcoords="offset points",ha="center",fontsize=7)
            ax.plot(range(len(STAGES)),y,color="#087e8b",lw=1)
            ax.set_title(lin)
            ax.set_xticks(range(len(STAGES)),["T2","T3","0–1","1–2","2–4","4–10","10–20","Adult"],rotation=45)
            ax.set_ylim(bottom=0)
            ax.grid(axis="y",alpha=.2)
        fig.suptitle(f"GATAD2B | {cohort} | median donor CPM, IQR; labels = donors")
        fig.supxlabel("Author age range; categorical spacing; ≥50 nuclei and ≥3 donors")
        fig.supylabel("CPM")
        fig.tight_layout()
        for ext in ("pdf","png"):
            fig.savefig(out/f"Fig03F_age_{cohort}.{ext}",dpi=160)
        plt.close(fig)
    fig, axes=plt.subplots(1,2,figsize=(11,4.8))
    for ax,metric in zip(axes,("UMI_CPM","detection_pct")):
        rows=[r for r in result if r["gene"]=="GATAD2B" and r["metric"]==metric
              and r["contrast"]=="prenatal_vs_postnatal"]
        x=np.arange(len(rows)); width=.23
        for i,(k,label,col) in enumerate((("composition","Weight shift","#6574bb"),
                ("within","Conditional rate shift","#087e8b"),("support","Exclusive support","#e19b49"))):
            ax.bar(x+(i-1)*width,[r[k] for r in rows],width,label=label,color=col)
        ax.scatter(x,[r["delta"] for r in rows],marker="D",color="black",label="Total change")
        ax.axhline(0,color="black",lw=.7)
        ax.set_xticks(x,[r["cohort"].replace("_","\n") for r in rows])
        ax.set_ylabel("CPM change" if metric=="UMI_CPM" else "Percentage-point change")
        ax.set_title("Captured UMI weighting" if metric=="UMI_CPM" else "Captured nucleus weighting")
    axes[0].legend(fontsize=8)
    fig.suptitle("GATAD2B: postnatal minus prenatal (descriptive)")
    fig.tight_layout()
    for ext in ("pdf","png"):
        fig.savefig(out/f"Fig03F_decomposition.{ext}",dpi=160)
    plt.close(fig)


def run(root,parent):
    sf=parent/"summary.json"
    need(sha(sf)==PARENT_SHA,"parent summary pin")
    s=json.loads(sf.read_text())
    need(s["status"]=="STEP03E_DESCRIPTIVE_PSEUDOBULK_PASS","parent status")
    for name in ("donor_lineage_pseudobulk.tsv","stage_lineage_summary.tsv"):
        need(sha(parent/name)==s["outputs"][name],"parent file pin: "+name)
    data,attrs=assemble(read_tsv(parent/"donor_lineage_pseudobulk.tsv"))
    need(len(attrs)==s["donors"],"donor count")
    results=[]; detail=[]
    for cohort in COHORTS:
        keys=[k for k in data if k[0]==cohort]
        cov=next(x for x in s["coverage"] if x["cohort"]==cohort)
        need(len(keys)==cov["donors"] and sum(int(data[k][:,0].sum()) for k in keys)==cov["nuclei"],"cohort reconciliation")
        need(sum(np.count_nonzero(data[k][:,0]) for k in keys)==cov["donor_lineage_groups"],"lineage reconciliation")
        for contrast,(early,late) in CONTRASTS.items():
            a=np.stack([data[k] for k in keys if attrs[k[1]][0] in early])
            b=np.stack([data[k] for k in keys if attrs[k[1]][0] in late])
            need(len(a)>=3 and len(b)>=3,"sparse contrast")
            for metric in ("UMI_CPM","detection_pct"):
                for gene in GENES:
                    w0,c0=group_moments(a,metric,gene)
                    w1,c1=group_moments(b,metric,gene)
                    r0,r1,comp,within,support,delta,common=decompose(w0,c0,w1,c1)
                    prefix=[cohort,contrast,metric,gene,len(a),len(b)]
                    result=dict(zip(("cohort","contrast","metric","gene","n_early","n_late"),prefix))
                    result.update(early=float(c0.sum()),late=float(c1.sum()),delta=float(delta.sum()),
                                  composition=float(comp.sum()),within=float(within.sum()),
                                  support=float(support.sum()),common_lineages=int(common.sum()))
                    results.append(result)
                    for j,lin in enumerate(LINEAGES):
                        detail.append([*prefix,lin,float(w0[j]),float(w1[j]),finite_or_blank(r0[j]),
                                       finite_or_blank(r1[j]),float(c0[j]),float(c1[j]),float(comp[j]),
                                       float(within[j]),float(support[j]),float(delta[j]),
                                       "COMMON" if common[j] else "NO_COMMON_SUPPORT",
                                       int(np.count_nonzero(a[:,j,0])),int(np.count_nonzero(b[:,j,0]))])
    out=root/"results/step03f"/datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out.mkdir(parents=True,exist_ok=False)
    header=list(results[0])
    write_tsv(out/"decomposition_summary.tsv",header,([r[k] for k in header] for r in results))
    write_tsv(out/"decomposition_lineage.tsv",["cohort","contrast","metric","gene","n_early","n_late",
        "lineage","weight_early","weight_late","conditional_rate_early","conditional_rate_late",
        "contribution_early","contribution_late","composition","within","support","delta","status",
        "donors_with_lineage_early","donors_with_lineage_late"],detail)
    figures(out,parent/"stage_lineage_summary.tsv",results)
    summary={"status":"STEP03F_DESCRIPTIVE_DECOMPOSITION_PASS","parent_summary_sha256":PARENT_SHA,
             "script_sha256":sha(Path(__file__)),"contrasts":len(results),
             "GATAD2B":[r for r in results if r["gene"]=="GATAD2B"],
             "limitations":"Equal donor mean of captured UMI CPM or detection percentage. Weights are UMI fractions or sampled nucleus fractions, not tissue cell proportions. Conditional rates are weighted across donors; within term is not cell-intrinsic causality. All cells retained, OUT included as source label; undefined group rates remain blank and exclusive-support contributions are separate. No tests or CIs. Cohorts overlap; stage bins cross-sectional and source/chemistry confounding possible.",
             "outputs":{p.name:sha(p) for p in sorted(out.iterdir())}}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    with zipfile.ZipFile(out/"evidence.zip","w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.name!="evidence.zip": z.write(p,p.name)
    print(json.dumps(summary,indent=2))
    print("EVIDENCE:",out/"evidence.zip")
    print("STEP03F DESCRIPTIVE DECOMPOSITION PASS")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument("--parent",type=Path,required=True)
    a=p.parse_args()
    run(a.root.resolve(),a.parent.resolve())
