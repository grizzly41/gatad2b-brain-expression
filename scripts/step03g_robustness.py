"""Exploratory donor bootstrap, deletion stability and source sensitivity."""
import argparse
import csv
import json
import zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from step03f_decomposition import (GENES, LINEAGES, COHORTS, CONTRASTS, assemble,
    decompose, group_moments, need, sha, read_tsv, write_tsv, PARENT_SHA as E_SHA)

F_SHA="768694e8d1b9bef9ae7c9aaa9f96e8f06ed4739f2682852001609b6711c57918"
METRICS=("UMI_CPM","detection_pct")
SEED=20261227


def draws(rng,n,b):
    return rng.multinomial(n,np.full(n,1/n),size=b).astype(float)/n


def cell_vectors(a,metric,gene):
    j=GENES.index(gene)
    den,idx,scale=(1,2+j,1e6) if metric=="UMI_CPM" else (0,2+len(GENES)+j,100.)
    d=a[:,:,den].sum(axis=1)
    need(np.all(d>0),"empty donor")
    return a[:,:,den]/d[:,None],scale*a[:,:,idx]/d[:,None]


def batch_terms(w0,c0,w1,c1):
    common=(w0>0)&(w1>0)
    r0=np.divide(c0,w0,out=np.zeros_like(c0),where=w0>0)
    r1=np.divide(c1,w1,out=np.zeros_like(c1),where=w1>0)
    comp=np.where(common,(w1-w0)*(r0+r1)/2,0).sum(axis=1)
    within=np.where(common,(w0+w1)*(r1-r0)/2,0).sum(axis=1)
    support=np.where(common,0,c1-c0).sum(axis=1)
    delta=(c1-c0).sum(axis=1)
    need(np.allclose(comp+within+support,delta,atol=1e-8),"resample closure")
    return np.column_stack([delta,comp,within,support]),common.sum(axis=1)


def evaluate(a,b,metric,gene,m0,m1):
    w0,c0=cell_vectors(a,metric,gene); w1,c1=cell_vectors(b,metric,gene)
    obs,support=batch_terms(w0.mean(0,keepdims=True),c0.mean(0,keepdims=True),
                           w1.mean(0,keepdims=True),c1.mean(0,keepdims=True))
    boot,bootsup=batch_terms(m0@w0,m0@c0,m1@w1,m1@c1)
    return obs[0],np.quantile(boot,[.025,.975],axis=0),int(support[0]),int(bootsup.min())


def deletion(a,b,metric,gene):
    w0,c0=cell_vectors(a,metric,gene); w1,c1=cell_vectors(b,metric,gene)
    # Enumerate each single-donor deletion, not all pair deletions.
    n,m=len(a),len(b)
    aw=(w0.sum(0)-w0)/(n-1); ac=(c0.sum(0)-c0)/(n-1)
    bw=(w1.sum(0)-w1)/(m-1); bc=(c1.sum(0)-c1)/(m-1)
    x,_=batch_terms(aw,ac,np.repeat(w1.mean(0,keepdims=True),n,axis=0),np.repeat(c1.mean(0,keepdims=True),n,axis=0))
    y,_=batch_terms(np.repeat(w0.mean(0,keepdims=True),m,axis=0),np.repeat(c0.mean(0,keepdims=True),m,axis=0),bw,bc)
    return np.vstack([x,y])


def partition(data,attrs,early,late):
    a=[v for k,v in data.items() if attrs[k][0] in early]
    b=[v for k,v in data.items() if attrs[k][0] in late]
    return a,b


def load_atomic(path,expected,attrs):
    # Source/chemistry/region stratum rows are disjoint per donor.
    reconstructed={}; source_by_donor={}; fc=[]; seen=set()
    for r in read_tsv(path):
        donor,stage,sex,lin,region,source,chem=(r[k] for k in
            ("donor","age_range","sex","lineage","region_broad","dataset","chemistry"))
        need(attrs.get(donor)==(stage,sex) and lin in LINEAGES,"atomic identity")
        key=(donor,stage,sex,lin,region,source,chem)
        need(key not in seen,"duplicate atomic key");seen.add(key)
        need(source_by_donor.setdefault(donor,source)==source,"source overlap: hold")
        n,lib=int(r["n_nuclei"]),int(r["total_umi"])
        u=[int(r[g+"_umi"]) for g in GENES];p=[int(r[g+"_positive"]) for g in GENES]
        need(n>0 and lib>=n and min(u)>=0 and sum(u)<=lib and
             all(0<=x<=min(n,y) for x,y in zip(p,u)),"invalid atomic counts")
        v=np.array([n,lib,*u,*p],dtype=np.int64);j=LINEAGES.index(lin)
        for c in ["all_regions"]+(["FC_all_sources"] if region=="FC" else [])+(
                ["FC_Velmeshev"] if region=="FC" and source=="Velmeshev" else []):
            reconstructed.setdefault((c,donor),np.zeros((len(LINEAGES),len(v)),dtype=np.int64))[j]+=v
        if region=="FC":fc.append((donor,source,chem,sex,j,v))
    need(set(reconstructed)==set(expected),"atomic donor reconciliation")
    need(all(np.array_equal(reconstructed[k],expected[k]) for k in expected),"atomic count reconciliation")
    return fc,source_by_donor


def subset(fc,predicate):
    result={}
    for donor,source,chem,sex,j,v in fc:
        if predicate(source,chem,sex):
            result.setdefault(donor,np.zeros((len(LINEAGES),len(v)),dtype=np.int64))[j]+=v
    return result


def scalar(a,metric):
    return cell_vectors(np.stack(a),metric,"GATAD2B")[1].sum(axis=1)


def source_standardized(groups,rng,b,p):
    # Equal weight across eligible sources, independent resampling within source-period.
    obs=0.;boot=np.zeros(b);null=np.zeros(p)
    for x,y in groups:
        n,m=len(x),len(y);obs+=y.mean()-x.mean()
        boot+=draws(rng,m,b)@y-draws(rng,n,b)@x
        pooled=np.r_[x,y]
        # Uniform label shuffle conditional on source group sizes.
        order=np.argsort(rng.random((p,n+m)),axis=1)
        null+=pooled[order[:,n:]].mean(axis=1)-pooled[order[:,:n]].mean(axis=1)
    obs/=len(groups);boot/=len(groups);null/=len(groups)
    return float(obs),np.quantile(boot,[.025,.975]).tolist(),float((1+np.count_nonzero(np.abs(null)>=abs(obs)-1e-12))/(p+1))


def plot(out,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4.5))
    for ax,metric in zip(axes,METRICS):
        r=[x for x in rows if x["gene"]=="GATAD2B" and x["metric"]==metric and
           x["contrast"]=="prenatal_vs_postnatal" and x["term"] in ("delta","within")]
        for i,x in enumerate(r):
            ax.plot([x["ci_low"],x["ci_high"]],[i,i],color="#087e8b",lw=2)
            ax.scatter(x["estimate"],i,color="#087e8b",zorder=3)
        ax.axvline(0,color="black",ls="--",lw=.8)
        ax.set_yticks(range(len(r)),[x["cohort"]+" | "+x["term"] for x in r],fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel("CPM change" if metric=="UMI_CPM" else "Percentage-point change")
        ax.set_title("UMI CPM" if metric=="UMI_CPM" else "Detection")
    fig.suptitle("GATAD2B: donor bootstrap, marginal 95% percentile intervals")
    fig.tight_layout()
    for ext in ("pdf","png"):fig.savefig(out/f"Fig03G_bootstrap.{ext}",dpi=170)
    plt.close(fig)


def run(root,e,f,b,p):
    need(b>=1000 and p>=1000,"minimum draws")
    need(sha(e/"summary.json")==E_SHA and sha(f/"summary.json")==F_SHA,"parent summary pin")
    es=json.loads((e/"summary.json").read_text());fs=json.loads((f/"summary.json").read_text())
    need(es["status"]=="STEP03E_DESCRIPTIVE_PSEUDOBULK_PASS" and
         fs["status"]=="STEP03F_DESCRIPTIVE_DECOMPOSITION_PASS","parent status")
    for path,s in ((e/"donor_lineage_pseudobulk.tsv",es),(e/"donor_atomic_strata.tsv",es),(f/"decomposition_summary.tsv",fs)):
        need(sha(path)==s["outputs"][path.name],"parent output pin")
    data,attrs=assemble(read_tsv(e/"donor_lineage_pseudobulk.tsv"))
    fc,source=load_atomic(e/"donor_atomic_strata.tsv",data,attrs)
    rng=np.random.default_rng(SEED)
    previous={(r["cohort"],r["contrast"],r["metric"],r["gene"]):r for r in read_tsv(f/"decomposition_summary.tsv")}
    need(len(previous)==156,"parent decomposition inventory")
    terms=("delta","composition","within","support");rows=[];loo=[]
    for cohort in COHORTS:
        d={k[1]:v for k,v in data.items() if k[0]==cohort}
        for contrast,(early,late) in CONTRASTS.items():
            a,b0=partition(d,attrs,early,late);a,b0=np.stack(a),np.stack(b0)
            need(len(a)>=3 and len(b0)>=3,"sparse main comparison")
            m0,m1=draws(rng,len(a),b),draws(rng,len(b0),b)
            for metric in METRICS:
                for gene in GENES:
                    obs,ci,common,min_support=evaluate(a,b0,metric,gene,m0,m1)
                    prior=previous[(cohort,contrast,metric,gene)]
                    need(np.allclose(obs,[float(prior[t]) for t in terms],atol=1e-8),"STEP03F replay")
                    base={"cohort":cohort,"contrast":contrast,"metric":metric,"gene":gene,
                          "n_early":len(a),"n_late":len(b0)}
                    for j,t in enumerate(terms):
                        rows.append({**base,"term":t,"estimate":float(obs[j]),"ci_low":float(ci[0,j]),
                                     "ci_high":float(ci[1,j]),"observed_common_lineages":common,
                                     "min_bootstrap_common_lineages":min_support})
                    if gene=="GATAD2B":
                        z=deletion(a,b0,metric,gene)
                        for j,t in enumerate(terms):
                            loo.append({**base,"term":t,"n_deletions":len(z),"min":float(z[:,j].min()),
                                        "max":float(z[:,j].max()),"negative":int((z[:,j]<0).sum()),
                                        "positive":int((z[:,j]>0).sum())})
    early,late=CONTRASTS["prenatal_vs_postnatal"]
    specs=[("FC_all",lambda s,c,x:True)]
    for v in sorted(set(source.values())):
        specs.extend([(f"source={v}",lambda s,c,x,v=v:s==v),(f"exclude_source={v}",lambda s,c,x,v=v:s!=v)])
    for v in sorted({r[2] for r in fc}):
        specs.append((f"chemistry={v}",lambda s,c,x,v=v:c==v))
    for v in sorted({r[3] for r in fc}):
        specs.append((f"sex={v}",lambda s,c,x,v=v:x==v))
    sensitivity=[];groups=[];eligible=[]
    for label,predicate in specs:
        a,b0=partition(subset(fc,predicate),attrs,early,late)
        for metric in METRICS:
            row={"subset":label,"metric":metric,"n_early":len(a),"n_late":len(b0),
                 "estimate":"","ci_low":"","ci_high":"","status":"SPARSE"}
            if len(a)>=3 and len(b0)>=3:
                x,y=scalar(a,metric),scalar(b0,metric)
                ci=np.quantile(draws(rng,len(y),b)@y-draws(rng,len(x),b)@x,[.025,.975])
                row.update(estimate=float(y.mean()-x.mean()),ci_low=float(ci[0]),ci_high=float(ci[1]),status="DESCRIPTIVE")
                if label.startswith("source=") and metric=="UMI_CPM":
                    groups.append((x,y));eligible.append(label)
            sensitivity.append(row)
    adjusted={"status":"INSUFFICIENT_COMMON_SOURCES","eligible_sources":eligible}
    if len(groups)>=2:
        est,ci,pval=source_standardized(groups,rng,b,p)
        adjusted.update(status="EXPLORATORY",estimate=est,ci95=ci,permutation_p=pval,
                        weighting="equal eligible source weights; source-period donor resampling",
                        excluded_sources=sorted(set(source.values())-{v.split("=",1)[1] for v in eligible}))
    out=root/"results/step03g"/datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out.mkdir(parents=True,exist_ok=False)
    for name,table in (("bootstrap.tsv",rows),("donor_deletion.tsv",loo),("FC_sensitivity.tsv",sensitivity)):
        header=list(table[0]);write_tsv(out/name,header,([r[k] for k in header] for r in table))
    plot(out,rows)
    summary={"status":"STEP03G_EXPLORATORY_ROBUSTNESS_PASS","parent_E_sha256":E_SHA,"parent_F_sha256":F_SHA,
        "script_sha256":sha(Path(__file__)),"bootstrap_draws":b,"permutation_draws":p,"seed":SEED,
        "replayed_contrasts":len(previous),"bootstrap_rows":len(rows),"deletion_rows":len(loo),
        "GATAD2B_primary":[r for r in rows if r["gene"]=="GATAD2B" and r["contrast"]=="prenatal_vs_postnatal"],
        "GATAD2B_deletion":[r for r in loo if r["contrast"]=="prenatal_vs_postnatal"],
        "FC_source_standardized_CPM":adjusted,
        "limitations":"Exploratory post-result sensitivity. Marginal percentile intervals, not simultaneous or adjusted for multiplicity; bootstrap recomputes support each draw. Single donor deletion. FC source standardized permutation conditions only on source, not chemistry/sex/region/age; exchangeability may fail. Eligible sources require ≥3 per period. Chemistry/sex subsets descriptive and potentially overlap. Captured nucleus and UMI fractions not tissue proportions. No causal inference.",
        "outputs":{q.name:sha(q) for q in sorted(out.iterdir())}}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    with zipfile.ZipFile(out/"evidence.zip","w",zipfile.ZIP_DEFLATED) as z:
        for q in sorted(out.iterdir()):
            if q.name!="evidence.zip":z.write(q,q.name)
    print(json.dumps(summary,indent=2))
    print("EVIDENCE:",out/"evidence.zip")
    print("STEP03G EXPLORATORY ROBUSTNESS PASS")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument("--step03e",type=Path,required=True)
    p.add_argument("--step03f",type=Path,required=True)
    p.add_argument("--bootstrap",type=int,default=20000)
    p.add_argument("--permutations",type=int,default=50000)
    a=p.parse_args()
    run(a.root.resolve(),a.step03e.resolve(),a.step03f.resolve(),a.bootstrap,a.permutations)
