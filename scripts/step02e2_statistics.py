#!/usr/bin/env python3
"""Exploratory donor-level statistics for an authenticated STEP02 result."""
import argparse, csv, hashlib, itertools, json, math, pathlib, random, statistics, sys, zipfile
from collections import defaultdict
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parents[1]
BOOTSTRAPS = 20000
PERMUTATIONS = 50000
EXACT_MAX = 100000
SEED = 20261225
MIN_N = 3


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read_tsv(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def verify_parent(parent, root):
    s = json.loads((parent/"summary.json").read_text())
    if s["status"] != "STEP02_DESCRIPTIVE_PASS":
        raise ValueError("Parent must be complete STEP02")
    for key, file in (("source_config_sha256","config/brainspan.json"),
                      ("script_sha256","scripts/step02_brainspan.py"),
                      ("acquire_script_sha256","scripts/step01_regions.py")):
        if sha(root/file) != s[key]:
            raise ValueError(f"Parent source hash mismatch: {file}")
    archive=root/"data/raw/brainspan"/s["source"]["file"]
    if sha(archive)!=s["source_sha256"] or s["source_sha256"]!=s["source"]["sha256"]:
        raise ValueError("Parent raw source hash mismatch")
    with zipfile.ZipFile(parent/"evidence.zip") as z:
        if len(z.namelist())!=len(set(z.namelist())) or set(z.namelist())!=set(s["outputs"])|{"summary.json"}:
            raise ValueError("Evidence member mismatch")
        if z.testzip() is not None or z.read("summary.json")!=(parent/"summary.json").read_bytes():
            raise ValueError("Evidence integrity/summary mismatch")
        for n,h in s["outputs"].items():
            if sha(parent/n)!=h or hashlib.sha256(z.read(n)).hexdigest()!=h:
                raise ValueError(f"Output pin mismatch: {n}")
    return s


def group_data(rows, expected):
    groups=defaultdict(list); unique=set(); donors={}; regions={}
    for r in rows:
        if r["ensembl_gene_id"]!="ENSG00000143614":
            raise ValueError("Target gene identity mismatch")
        key=(r["donor_id"],r["structure_id"])
        if key in unique:raise ValueError("Duplicate donor-region")
        unique.add(key)
        age=float(r["age_value"])
        value=float(r["RPKM"])
        if not math.isfinite(value) or value<0 or not math.isfinite(age) or age<0:
            raise ValueError("Invalid RPKM or age")
        if r["gender"] not in ("M","F") or r["period"] not in ("prenatal","postnatal"):
            raise ValueError("Unexpected donor attributes")
        unit="pcw" if r["period"]=="prenatal" else "years"
        if r["age_unit"]!=unit:raise ValueError("Age unit conflict")
        d=(r["period"],r["age"],age,r["gender"],r["stage"])
        if donors.setdefault(r["donor_id"],d)!=d:raise ValueError("Donor inconsistency")
        if regions.setdefault(r["structure_acronym"],r["structure_id"])!=r["structure_id"]:
            raise ValueError("Region inconsistency")
        groups[r["structure_acronym"]].append({**r,"RPKM":value,"age_value":age})
    observed=(len(rows),len(donors),len(groups))
    if observed!=expected:raise ValueError(f"Cohort mismatch: {observed} != {expected}")
    return groups


def groups_by_period(rows):
    return ([r["RPKM"] for r in rows if r["period"]=="prenatal"],
            [r["RPKM"] for r in rows if r["period"]=="postnatal"])


def median(x):return statistics.median(x)


def effect(a,b):
    ma=median(a) if a else None; mb=median(b) if b else None
    return dict(n_prenatal=len(a),n_postnatal=len(b),
                prenatal_median_RPKM=ma,postnatal_median_RPKM=mb,
                post_minus_pre_RPKM=mb-ma if a and b else None,
                post_over_pre_ratio=mb/ma if a and b and ma>0 else None)


def ranks2(values):
    # Twice the average rank, exactly integer including ties.
    order=sorted(range(len(values)),key=values.__getitem__)
    ranks=[0]*len(values);i=0
    while i<len(order):
        j=i+1
        while j<len(order) and values[order[j]]==values[order[i]]:j+=1
        for k in order[i:j]:ranks[k]=i+1+j
        i=j
    return ranks


def permutation(a,b,rng,draws=PERMUTATIONS):
    ranks=ranks2(a+b);n=len(a);N=len(ranks);center=n*(N+1)
    observed=abs(sum(ranks[:n])-center)
    total=math.comb(N,n)
    if total<=EXACT_MAX:
        exceed=sum(abs(sum(ranks[i] for i in ix)-center)>=observed
                   for ix in itertools.combinations(range(N),n))
        return exceed/total,"EXACT_RANK_PERMUTATION",total
    exceed=sum(abs(sum(ranks[i] for i in rng.sample(range(N),n))-center)>=observed
               for _ in range(draws))
    return (exceed+1)/(draws+1),"MONTE_CARLO_RANK_PERMUTATION",draws


def percentile(sorted_x,q):
    z=(len(sorted_x)-1)*q;i=int(z);j=min(i+1,len(sorted_x)-1)
    return sorted_x[i]+(z-i)*(sorted_x[j]-sorted_x[i])


def bootstrap(a,b,rng,draws=BOOTSTRAPS):
    diffs=[];ratios=[]
    for _ in range(draws):
        ma=median(rng.choices(a,k=len(a)));mb=median(rng.choices(b,k=len(b)))
        diffs.append(mb-ma)
        if ma>0:ratios.append(mb/ma)
    diffs.sort();ratios.sort()
    return dict(delta_ci95_low=percentile(diffs,.025),delta_ci95_high=percentile(diffs,.975),
                ratio_ci95_low=percentile(ratios,.025) if len(ratios)==draws else None,
                ratio_ci95_high=percentile(ratios,.975) if len(ratios)==draws else None,
                valid_ratio_bootstraps=len(ratios),bootstrap_draws=draws)


def holm(pvalues):
    ordered=sorted(pvalues,key=pvalues.get);m=len(ordered);high=0;result={}
    for i,k in enumerate(ordered):
        high=max(high,min(1,(m-i)*pvalues[k]));result[k]=high
    return result


def seed(region,label):
    return int.from_bytes(hashlib.sha256(f"{SEED}:{region}:{label}".encode()).digest()[:8],"big")


def analyze(groups, boot=BOOTSTRAPS, perm=PERMUTATIONS):
    primary=[];sens=[];pvals={}
    for region,rows in sorted(groups.items()):
        a,b=groups_by_period(rows);e=effect(a,b)
        rec={"region":region,**e,"status":"INSUFFICIENT_DONORS","p_raw":None,
             "p_holm":None,"permutation_method":None,"permutation_count":None,
             "delta_ci95_low":None,"delta_ci95_high":None,"ratio_ci95_low":None,
             "ratio_ci95_high":None,"valid_ratio_bootstraps":None,"bootstrap_draws":None}
        if min(len(a),len(b))>=MIN_N:
            p,method,n=permutation(a,b,random.Random(seed(region,"perm")),perm)
            rec.update(status="EXPLORATORY",p_raw=p,permutation_method=method,permutation_count=n,
                       **bootstrap(a,b,random.Random(seed(region,"boot")),boot))
            pvals[region]=p
        primary.append(rec)
        # Separate sensitivity estimates, no additional hypothesis tests.
        subsets={"8–26 pcw vs adult":[r for r in rows if
                 (r["period"]=="prenatal" and 8<=r["age_value"]<=26) or
                 (r["period"]=="postnatal" and r["age_value"]>=18)],
                 "male":[r for r in rows if r["gender"]=="M"],
                 "female":[r for r in rows if r["gender"]=="F"]}
        for label,subset in subsets.items():
            u,v=groups_by_period(subset);fx=effect(u,v);ok=min(len(u),len(v))>=MIN_N
            if not ok:fx.update(post_minus_pre_RPKM=None,post_over_pre_ratio=None)
            sens.append({"region":region,"subset":label,**fx,"status":"DESCRIPTIVE_ONLY" if ok else "INSUFFICIENT_DONORS"})
    adjusted=holm(pvals)
    for r in primary:
        r["p_holm"]=adjusted.get(r["region"])
    return primary,sens


def write_tsv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)


def figure(dest,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    vals=sorted([r for r in rows if r["status"]=="EXPLORATORY"],key=lambda r:r["post_minus_pre_RPKM"])
    fig,ax=plt.subplots(figsize=(10,7),layout="constrained")
    if vals:
        for i,r in enumerate(vals):
            ax.plot([r["delta_ci95_low"],r["delta_ci95_high"]],[i,i],color="#607482",lw=2)
            ax.scatter(r["post_minus_pre_RPKM"],i,color="#267185",s=40,zorder=3)
        ax.set_yticks(range(len(vals)),[f'{r["region"]} ({r["n_prenatal"]}/{r["n_postnatal"]})' for r in vals])
    ax.axvline(0,color="#555555",ls="--")
    ax.set_xlabel("Postnatal minus prenatal median RPKM")
    ax.set_title("Within-region donor bootstrap: median differences\n95% marginal percentile intervals; labels show donor counts")
    fig.savefig(dest/"Fig02E_donor_bootstrap.pdf");fig.savefig(dest/"Fig02E_donor_bootstrap.png",dpi=200)
    plt.close(fig)


def run(root,parent):
    s=verify_parent(parent,root)
    rows=read_tsv(parent/"donor_region_expression.tsv")
    groups=group_data(rows,(s["donor_region_rows"],s["counts"]["donors"],s["counts"]["regions"]))
    primary,sens=analyze(groups)
    eligible=[r for r in primary if r["status"]=="EXPLORATORY"]
    if len(eligible)!=s["contrast_eligible_regions"]:raise ValueError("Eligible region count changed")
    # Independently verify previous reported median differences and deletion counts/ranges.
    prev={r["structure_acronym"]:r for r in read_tsv(parent/"region_period_contrast.tsv")}
    deletions={r["structure_acronym"]:r for r in read_tsv(parent/"region_donor_sensitivity.tsv")}
    deletion_count=0;stable=0
    for r in eligible:
        k=r["region"];a,b=groups_by_period(groups[k]);p=prev[k];d=deletions[k]
        def same(x,y):return math.isclose(float(x),float(y),rel_tol=1e-12,abs_tol=1e-12)
        if not same(r["post_minus_pre_RPKM"],p["post_minus_pre_RPKM"]):
            raise ValueError("Prior effect mismatch")
        ds=[median(b[:j]+b[j+1:])-median(a[:i]+a[i+1:])
            for i in range(len(a)) for j in range(len(b))]
        if len(ds)!=int(d["deletion_pairs"]) or not same(min(ds),d["min_post_minus_pre"]) or not same(max(ds),d["max_post_minus_pre"]):
            raise ValueError("Prior deletion sensitivity mismatch")
        deletion_count+=len(ds);stable+=all(x<0 for x in ds)
    if deletion_count!=s["sensitivity_deletion_pairs"] or stable!=s["sensitivity_all_deletions_post_lower_regions"]:
        raise ValueError("Previous summary mismatch")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/"results/step02e2"/stamp;dest.mkdir(parents=True,exist_ok=False)
    write_tsv(dest/"region_statistics.tsv",primary);write_tsv(dest/"region_subgroup_sensitivity.tsv",sens)
    figure(dest,primary)
    summary={"status":"STEP02E2_EXPLORATORY_STATISTICS_PASS","utc":stamp,"parent":str(parent),
             "parent_summary_sha256":sha(parent/"summary.json"),"parent_evidence_sha256":sha(parent/"evidence.zip"),
             "script_sha256":sha(pathlib.Path(__file__)),"python":sys.version,
             "bootstrap_draws":BOOTSTRAPS,"permutation_draws":PERMUTATIONS,"exact_max":EXACT_MAX,"seed":SEED,
             "tested_regions":len(eligible),"holm_p_lt_0_05":sum(r["p_holm"]<.05 for r in eligible),
             "delta_ci95_entirely_negative":sum(r["delta_ci95_high"]<0 for r in eligible),
             "verified_deletion_pairs":deletion_count,"verified_stable_regions":stable,
             "subgroups":{k:{"eligible":sum(r["subset"]==k and r["status"]=="DESCRIPTIVE_ONLY" for r in sens),
                            "post_lower":sum(r["subset"]==k and r["status"]=="DESCRIPTIVE_ONLY" and r["post_minus_pre_RPKM"]<0 for r in sens)}
                          for k in ("8–26 pcw vs adult","male","female")},
             "limitations":"Observational cross-sectional data. Rank permutation tests distributional differences under exchangeability; no adjustment for age, sex, batch, cellular composition. Holm controls multiplicity across 16 shared-donor regional tests without independence assumption. Percentile bootstrap CIs are marginal, not simultaneous; sparse groups and confounding limit inference.",
             "outputs":{p.name:sha(p) for p in sorted(dest.iterdir())}}
    (dest/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n")
    with zipfile.ZipFile(dest/"evidence.zip","x",compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(dest.iterdir()):
            if p.name!="evidence.zip":z.write(p,p.name)
    print(json.dumps(summary,indent=2,ensure_ascii=False))
    for r in eligible:
        print(r["region"],"n",r["n_prenatal"],r["n_postnatal"],"delta",round(r["post_minus_pre_RPKM"],3),
              "CI",round(r["delta_ci95_low"],3),round(r["delta_ci95_high"],3),"Holm p",r["p_holm"])
    print("EVIDENCE:",dest/"evidence.zip")


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--root",type=pathlib.Path,default=ROOT)
    ap.add_argument("--parent",required=True,type=pathlib.Path)
    args=ap.parse_args();run(args.root.resolve(),args.parent.resolve())
