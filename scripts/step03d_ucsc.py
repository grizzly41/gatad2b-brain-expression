"""Full coordinate validation and selected-gene UMI extraction, without densifying."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import platform
import warnings
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_sources(root, cfg):
    p = root / cfg["directory"]
    manifest = root / cfg["source_manifest"]
    m = json.loads(manifest.read_text())
    require(m["status"] == "STEP03CR3_ACQUISITION_PASS", "parent status")
    for field in ("dataset", "doi", "genes", "nuclei", "target_symbol",
                  "target_ensembl", "target_row_1based"):
        require(m[field] == cfg[field], f"parent mismatch: {field}")
    require(set(m["files"]) == set(cfg["files"]), "parent file inventory")
    for name, (size, digest) in cfg["files"].items():
        file = p / name
        require(m["files"][name] == {"bytes": size, "sha256": digest},
                f"parent pin mismatch: {name}")
        require(file.stat().st_size == size and sha(file) == digest,
                f"source pin mismatch: {name}")
        print("PIN PASS", name, flush=True)
    return p, sha(manifest)


def read_lines(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return [line.rstrip("\r\n") for line in f]


def identify(genes, panel, target, target_row):
    require(len(panel) == len(set(panel)) and target in panel, "panel identity")
    counts = Counter(genes)
    rows, missing = {}, []
    for g in panel:
        hits = counts[g]
        require(hits <= 1, f"ambiguous symbol: {g}")
        if not hits:
            missing.append(g)
        else:
            rows[g] = genes.index(g) + 1
    require(rows.get(target) == target_row, "target row mismatch")
    return rows, missing


def metadata(path, cells):
    fields = ("Age", "Age_(days)", "Age_Range", "Chemistry", "Dataset",
              "Individual", "PMI", "Region", "Region_Broad", "Sample",
              "Seurat_clusters", "Sex", "Sex_Original", "Lineage")
    distributions = {name: Counter() for name in fields}
    donor_values = {name: {} for name in ("Age", "Age_(days)", "Sex")}
    sample_donors = {}
    missing_tokens = {"", "na", "n/a", "nan", "unknown", "none", "null"}
    count = 0
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames is not None and len(set(reader.fieldnames)) ==
                len(reader.fieldnames), "metadata header")
        require(set(fields) | {"Cell_ID"} <= set(reader.fieldnames),
                "missing metadata columns")
        for row in reader:
            require(None not in row and all(v is not None for v in row.values()),
                    "metadata row width")
            require(count < len(cells) and row["Cell_ID"] == cells[count],
                    "metadata barcode order mismatch")
            count += 1
            for name in fields:
                distributions[name][row[name]] += 1
            donor = row["Individual"]
            sample = row["Sample"]
            if donor.strip().lower() not in missing_tokens:
                for name, mapping in donor_values.items():
                    value = row[name]
                    if value.strip().lower() not in missing_tokens:
                        mapping.setdefault(donor, set()).add(value)
                if sample.strip().lower() not in missing_tokens:
                    sample_donors.setdefault(sample, set()).add(donor)
    require(count == len(cells), "metadata length")
    # Do not expose donor/sample identifiers in summary or evidence.
    summary = {name: {"unique": len(c),
                      "missing_or_unknown": sum(v for k, v in c.items()
                                               if k.strip().lower() in missing_tokens)}
               for name, c in distributions.items()}
    for name in ("Age_Range", "Chemistry", "Dataset", "Region_Broad", "Sex", "Lineage"):
        summary[name]["distribution"] = dict(distributions[name])
    summary["donor_conflicts"] = {name: sum(len(v) > 1 for v in mapping.values())
                                  for name, mapping in donor_values.items()}
    summary["samples_multiple_donors"] = sum(len(v) > 1 for v in sample_donors.values())
    return summary


def scan(path, shape, entries, selected, block=1_000_000):
    """Arbitrary coordinate order; exact global duplicate detection via packed bitmap."""
    ng, nc = shape
    require(ng > 0 and nc > 0 and 0 < entries <= ng * nc, "invalid dimensions")
    require(ng * nc <= np.iinfo(np.int64).max - 7 and block > 0, "size limit")
    require(len(set(selected)) == len(selected) and all(1 <= r <= ng for r in selected),
            "invalid selected rows")
    bitmap = np.zeros((ng * nc + 7) // 8, dtype=np.uint8)
    totals = np.zeros(nc, dtype=np.int64)
    extracted = np.zeros((len(selected), nc), dtype=np.int64)
    mapping = np.full(ng, -1, dtype=np.int32)
    for i, row in enumerate(selected):
        mapping[row - 1] = i
    n = zeros = maximum = 0
    integer_limit = np.iinfo(np.int64).max // ng
    with gzip.open(path, "rb") as f:
        require(f.readline().lower().split() ==
                [b"%%matrixmarket", b"matrix", b"coordinate", b"integer", b"general"],
                "matrix encoding")
        for line in f:
            if line.strip() and not line.startswith(b"%"):
                require(tuple(map(int, line.split())) == (ng, nc, entries), "matrix shape")
                break
        else:
            raise ValueError("missing dimensions")
        while True:
            lines = list(itertools.islice(f, block))
            if not lines:
                break
            # NumPy's integer reader may warn on float-formatted input; reject it.
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                a = np.loadtxt(lines, dtype=np.int64, comments=None, ndmin=2)
            require(a.shape == (len(lines), 3), "matrix record width/blank line")
            r, c, v = a.T
            require(np.all((r >= 1) & (r <= ng)) and np.all((c >= 1) & (c <= nc)),
                    "coordinate range")
            require(np.all((v >= 0) & (v <= integer_limit)), "invalid count or overflow risk")
            require(n + len(a) <= entries, "excess records")
            r = r - 1
            c = c - 1
            key = c * ng + r
            # Fast path for ordered input; otherwise test uniqueness explicitly.
            if len(key) > 1 and not np.all(key[1:] > key[:-1]):
                require(len(np.unique(key)) == len(key), "duplicate within block")
            byte = key >> 3
            mask = np.left_shift(np.uint8(1), (key & 7).astype(np.uint8))
            require(not np.any(bitmap[byte] & mask), "duplicate across blocks")
            np.bitwise_or.at(bitmap, byte, mask)
            np.add.at(totals, c, v)
            slot = mapping[r]
            hit = slot >= 0
            extracted[slot[hit], c[hit]] = v[hit]
            n += len(a)
            zeros += int(np.count_nonzero(v == 0))
            maximum = max(maximum, int(v.max()))
            if n % (block * 25) == 0 or n == entries:
                print(f"SCAN {n:,}/{entries:,} ({100*n/entries:.2f}%)", flush=True)
    require(n == entries, "declared entry count mismatch")
    return totals, extracted, {"entries": n, "explicit_zero_entries": zeros,
                               "max_stored_count": maximum,
                               "zero_total_nuclei": int(np.count_nonzero(totals == 0)),
                               "duplicate_coordinates": 0}


def run(root, block):
    config = root / "config/velmeshev_ucsc.json"
    cfg = json.loads(config.read_text())
    p, parent_sha = verify_sources(root, cfg)
    genes = read_lines(p / "features.tsv.gz")
    cells = read_lines(p / "barcodes.tsv.gz")
    require(len(genes) == cfg["genes"] and all(genes), "gene list")
    require(len(cells) == cfg["nuclei"] and len(set(cells)) == len(cells)
            and all(cells), "cell list")
    rows, missing = identify(genes, cfg["panel"], cfg["target_symbol"], cfg["target_row_1based"])
    meta = metadata(p / "meta.tsv", cells)
    print("PANEL ROWS", rows, "ABSENT", missing, flush=True)
    print("METADATA QC", json.dumps(meta, ensure_ascii=False), flush=True)
    totals, counts, qc = scan(p / "matrix.mtx.gz", (len(genes), len(cells)),
                             cfg["entries"], list(rows.values()), block)
    require(np.all(counts.sum(axis=0) <= totals), "panel UMI exceeds total")
    out = root / "results/step03d" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out.mkdir(parents=True, exist_ok=False)
    cellfile = out / "cell_counts.tsv.gz"
    with gzip.open(cellfile, "wt", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["Cell_ID", "total_umi", *rows])
        for i, cell in enumerate(cells):
            writer.writerow([cell, int(totals[i]), *map(int, counts[:, i])])
    panel_summary = {}
    for g, x in zip(rows, counts):
        panel_summary[g] = {"row_1based": rows[g], "positive_nuclei": int(np.count_nonzero(x)),
                            "sum_umi": sum(map(int, x)),
                            "detection_fraction_all_nuclei": float(np.count_nonzero(x)/len(cells))}
    summary = {"status": "STEP03D_EXTRACTION_PASS", "dataset": cfg["dataset"], "doi": cfg["doi"],
               "source_manifest_sha256": parent_sha, "config_sha256": sha(config),
               "script_sha256": sha(Path(__file__)), "python": platform.python_version(),
               "numpy": np.__version__, "block": block, "genes": len(genes), "nuclei": len(cells),
               "matrix_qc": qc, "total_umi": sum(map(int, totals)),
               "panel": panel_summary, "absent_panel_genes": missing,
               "metadata": meta, "outputs": {"cell_counts.tsv.gz": sha(cellfile)},
               "limitations": "Symbols from source; no within-file Ensembl ID. Counts and detection are descriptive, not donor-adjusted. Missing panel genes are not zero; zero-total cells retained for QC. Source files pinned locally."}
    sf = out / "summary.json"
    sf.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    # Evidence omits cell identifiers and per-cell records.
    with zipfile.ZipFile(out / "evidence.zip", "w", zipfile.ZIP_DEFLATED) as z:
        z.write(sf, "summary.json")
        z.write(config, "velmeshev_ucsc.json")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print("EVIDENCE:", out / "evidence.zip")
    print("STEP03D EXTRACTION PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--block", type=int, default=1_000_000)
    args = parser.parse_args()
    run(args.root.resolve(), args.block)
