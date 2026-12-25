#!/usr/bin/env python3
"""Extract exact, explicit HPA archive keys; preserve biological gene identity."""
import argparse, csv, hashlib, io, json, math, os, pathlib, re, subprocess, sys, tempfile, zipfile
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parents[1]

def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def extract(path, source):
    with zipfile.ZipFile(path) as z:
        members = [x for x in z.namelist() if not x.startswith("__MACOSX/") and x.endswith(".tsv")]
        if len(members) != 1:
            raise ValueError(f"Expected one TSV in {path.name}, got {members}")
        with z.open(members[0]) as b:
            reader = csv.DictReader(io.TextIOWrapper(b, encoding="utf-8-sig", newline=""), delimiter="\t")
            headers = reader.fieldnames or []
            lookup = {x.strip().casefold(): x for x in headers}
            def col(*names):
                found = [lookup[n] for n in names if n in lookup]
                if len(found) != 1:
                    raise ValueError(f"Column ambiguity {names}: {headers}")
                return found[0]
            g = col("gene", "ensembl gene id", "ensembl gene identifier", "gene id")
            gene_name = col("gene name", "gene symbol")
            region = col("brain region", "region", "brain_region")
            ntpm = col("ntpm")
            rows = []
            seen = set()
            for r in reader:
                gid = r[g].strip()
                if re.sub(r"\.\d+$", "", gid) != source["source_gene"]:
                    continue
                if r[gene_name].strip() != source["source_symbol"]:
                    raise ValueError(f"{source['id']}: source symbol conflicts with configured archive key: {r}")
                label = r[region].strip()
                value = float(r[ntpm])
                if not label or label.casefold() in seen or not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid or duplicate region for {source['id']}: {r}")
                seen.add(label.casefold())
                rows.append({"dataset":source["id"],"species":source["species"],
                             "gene_id":source["gene"],"symbol":source["symbol"],
                             "source_gene_id":gid,"source_gene_symbol":r[gene_name].strip(),
                             "source_gene_namespace":source["source_gene_namespace"],
                             "region":label,"nTPM":value})
            if len(rows) != source["regions"]:
                raise ValueError(f"{source['id']}: expected {source['regions']} regions; observed {len(rows)}. Check source_gene, source_symbol and pinned release; no automatic correction.")
            return rows, headers, members[0]

def acquire(source, raw, download):
    p = raw / source["file"]
    if not p.exists():
        if not download:
            raise FileNotFoundError(f"{p}: place official archive here or use --download")
        with tempfile.NamedTemporaryFile(dir=raw, suffix=".part", delete=False) as f:
            tmp = pathlib.Path(f.name)
        try:
            subprocess.run(["curl","--fail","--location","--retry","3","--connect-timeout","30",
                            "--max-time","1200","--output",str(tmp),source["url"]],check=True)
            if not zipfile.is_zipfile(tmp):
                raise ValueError(f"Not a valid ZIP: {source['url']}")
            # Atomic, no-overwrite publication on the same filesystem.
            os.link(tmp,p)
        finally:
            tmp.unlink(missing_ok=True)
    return p

def run(root, download=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sources = json.loads((root/"config/sources.json").read_text())
    raw = root/"data/raw/hpa"
    raw.mkdir(parents=True, exist_ok=True)
    full, metadata = [], []
    for source in sources:
        p = acquire(source, raw, download)
        h = sha256(p)
        if h != source["sha256"]:
            raise ValueError(f"{source['id']}: archive SHA256 mismatch: expected {source['sha256']}, observed {h}. Review release; do not overwrite input.")
        rows, headers, member = extract(p, source)
        if sha256(p) != h:
            raise RuntimeError(f"Input changed while reading: {p}")
        full.extend(rows)
        metadata.append({**source,"sha256":h,"bytes":p.stat().st_size,"member":member,"headers":headers,"rows":len(rows)})
        print(source["id"],len(rows),h,flush=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest = root/"results/step01"/stamp
    dest.mkdir(parents=True, exist_ok=False)
    with (dest/"expression.tsv").open("w",newline="",encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(full[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(full)
    fig, axes = plt.subplots(1,len(sources),figsize=(14,6),layout="constrained")
    for ax, source in zip(axes,sources):
        rows = sorted((r for r in full if r["dataset"] == source["id"]), key=lambda r:r["nTPM"])
        ax.barh([r["region"] for r in rows],[r["nTPM"] for r in rows], color="#267185")
        ax.set_title(source["id"]+" / "+source["symbol"])
        ax.set_xlabel("nTPM (dataset-specific)")
        ax.grid(axis="x",alpha=.2)
        ax.set_axisbelow(True)
    fig.suptitle("GATAD2B / Gatad2b: region-level RNA expression\nSeparate axes; no cross-dataset abundance inference")
    fig.savefig(dest/"Fig01_region_expression.pdf")
    fig.savefig(dest/"Fig01_region_expression.png",dpi=220)
    plt.close(fig)
    summary = {"status":"REGION_EXTRACTION_PASS_SCIENTIFIC_INTERPRETATION_PENDING",
               "reference_release":"HPA v26.0 / Ensembl 109 per source documentation; actual archive release not independently verified",
               "utc":stamp,"python":sys.version,"matplotlib":matplotlib.__version__,
               "schema_version":"STEP01R1",
               "source_config_sha256":sha256(root/"config/sources.json"),
               "script_sha256":sha256(pathlib.Path(__file__)),
               "inputs":metadata,"rows":len(full),
               "outputs":{p.name:sha256(p) for p in dest.iterdir() if p.is_file()}}
    (dest/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n")
    with zipfile.ZipFile(dest/"evidence.zip","x",compression=zipfile.ZIP_DEFLATED) as z:
        for name in ["expression.tsv","Fig01_region_expression.pdf","Fig01_region_expression.png","summary.json"]:
            z.write(dest/name,name)
    print("EVIDENCE:",dest/"evidence.zip")
    return dest

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root",type=pathlib.Path,default=ROOT)
    ap.add_argument("--download",action="store_true")
    a = ap.parse_args()
    run(a.root.resolve(),a.download)
