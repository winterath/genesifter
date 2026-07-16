"""Prioritize uncertain ClinVar variants for a rare-disease gene.

This is intentionally a small, auditable pipeline: source records are retained,
external responses are cached, and every score component is visible in the CSV.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
ENSEMBL_URL = "https://rest.ensembl.org/vep/human/hgvs/{}?content-type=application/json"
UCSC_URL = "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP100way;chrom={};start={};end={}"
GNOMAD_URL = "https://gnomad.broadinstitute.org/api"


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def request_json(url: str, cache: Path, *, method: str = "get", payload: Any = None, sleep: float = 0.2) -> Any:
    key = hashlib.sha256((method + url + json.dumps(payload, sort_keys=True, default=str)).encode()).hexdigest()
    path = cache / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    time.sleep(sleep)
    try:
        body = json.dumps(payload).encode("utf-8") if method == "post" else None
        request = urllib.request.Request(url, data=body, headers={"User-Agent": "rare-variant-pipeline/1.0 (research use)", "Content-Type": "application/json"}, method=method.upper())
        with urllib.request.urlopen(request, timeout=60) as response:
            data = json.loads(response.read().decode("utf-8"))
        path.write_text(json.dumps(data), encoding="utf-8")
        return data
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as exc:
        path.write_text(json.dumps({"_error": str(exc)}), encoding="utf-8")
        return {"_error": str(exc)}


def stream_clinvar(source: str, gene: str, assembly: str) -> Iterable[Dict[str, str]]:
    opener = gzip.open if source.lower().endswith((".gz", ".bgz")) else open
    with opener(source, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row.get("Assembly") != assembly:
                continue
            genes = row.get("GeneSymbol", "")
            if gene.upper() not in {x.strip().upper() for x in genes.split(",") if x.strip()}:
                continue
            significance = row.get("ClinicalSignificance", "")
            if "Uncertain_significance" not in significance:
                continue
            row["_gene"] = gene
            yield row


def first(row: Dict[str, str], *keys: str) -> str:
    for key in keys:
        if row.get(key):
            return row[key]
    return ""


def parse_position(row: Dict[str, str]) -> Optional[Dict[str, str]]:
    chrom = first(row, "Chromosome")
    pos = first(row, "Start")
    ref = first(row, "ReferenceAlleleVCF")
    alt = first(row, "AlternateAlleleVCF")
    if not (chrom and pos and ref and alt):
        return None
    return {"chrom": chrom if chrom.startswith("chr") else "chr" + chrom, "pos": pos, "ref": ref, "alt": alt}


def protein_hgvs(row: Dict[str, str]) -> str:
    value = first(row, "HGVS_Prot", "HGVS_Protein", "ProteinChange")
    # ClinVar commonly emits NP_...:p.X; Ensembl accepts the protein HGVS body.
    if ":p." in value:
        return value[value.index(":p.") + 1:]
    return value if value.startswith("p.") else ""


def annotate_vep(row: Dict[str, str], cache: Path, sleep: float) -> Dict[str, Any]:
    hgvs = protein_hgvs(row)
    if not hgvs:
        return {"vep_error": "no protein HGVS in ClinVar row"}
    data = request_json(ENSEMBL_URL.format(hgvs), cache, sleep=sleep)
    if isinstance(data, dict) and data.get("_error"):
        return {"vep_error": data["_error"]}
    transcripts = data[0].get("transcript_consequences", []) if isinstance(data, list) and data else []
    picked = next((t for t in transcripts if t.get("gene_symbol", "").upper() == row["_gene"].upper()), transcripts[0] if transcripts else {})
    return {
        "vep_consequence": ",".join(picked.get("consequence_terms", [])),
        "sift_prediction": picked.get("sift_prediction", ""),
        "sift_score": picked.get("sift_score", ""),
        "polyphen_prediction": picked.get("polyphen_prediction", ""),
        "polyphen_score": picked.get("polyphen_score", ""),
        "transcript": picked.get("transcript_id", ""),
    }


def annotate_conservation(row: Dict[str, str], cache: Path, sleep: float) -> Dict[str, Any]:
    p = parse_position(row)
    if not p or len(p["ref"]) != 1 or len(p["alt"]) != 1:
        return {"phyloP100way": "", "conservation_error": "not a SNV with GRCh38 coordinates"}
    url = UCSC_URL.format(p["chrom"], int(p["pos"]) - 1, int(p["pos"]))
    data = request_json(url, cache, sleep=sleep)
    values = data.get("phyloP100way", []) if isinstance(data, dict) else []
    score = values[0].get("value", "") if values else ""
    return {"phyloP100way": score, "conservation_error": "" if score != "" else "no score returned"}


def annotate_gnomad(row: Dict[str, str], cache: Path, sleep: float) -> Dict[str, Any]:
    p = parse_position(row)
    if not p or len(p["ref"]) != 1 or len(p["alt"]) != 1:
        return {"gnomad_af": "", "gnomad_error": "not a SNV with GRCh38 coordinates"}
    variant_id = f"{p['chrom']}".replace("chr", "") + "-" + p["pos"] + "-" + p["ref"] + "-" + p["alt"]
    query = "query($variantId:String!){variant(variantId:$variantId,dataset:gnomad_r4){genome{ac an af}exome{ac an af}}}"
    data = request_json(GNOMAD_URL, cache, method="post", payload={"query": query, "variables": {"variantId": variant_id}}, sleep=sleep)
    variant = data.get("data", {}).get("variant", {}) if isinstance(data, dict) else {}
    populations = [variant.get("genome"), variant.get("exome")]
    afs = [x.get("af") for x in populations if isinstance(x, dict) and x.get("af") is not None]
    return {"gnomad_af": max(afs) if afs else "", "gnomad_error": "" if afs else data.get("errors", [{}])[0].get("message", "not found") if isinstance(data, dict) else "not found"}


def number(value: Any) -> Optional[float]:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def score(row: Dict[str, Any]) -> Dict[str, Any]:
    points = 0
    af = number(row.get("gnomad_af"))
    if af is not None and af <= 1e-5:
        points += 2
    elif af is None:
        points += 0
    elif af > 0.01:
        points -= 2
    if str(row.get("sift_prediction", "")).lower() == "deleterious":
        points += 2
    if str(row.get("polyphen_prediction", "")).lower() in {"probably_damaging", "possibly_damaging"}:
        points += 2
    conservation = number(row.get("phyloP100way"))
    if conservation is not None and conservation >= 2:
        points += 2
    consequence = str(row.get("vep_consequence", ""))
    if any(x in consequence for x in ("missense_variant", "stop_gained", "frameshift_variant", "splice")):
        points += 1
    row["priority_score"] = points
    row["priority_tier"] = "high" if points >= 6 else "medium" if points >= 3 else "low"
    return row


def write_report(rows: List[Dict[str, Any]], path: Path, gene: str, source: str) -> None:
    high = [r for r in rows if r.get("priority_tier") == "high"]
    lines = [f"# {gene} uncertain-variant triage", "", f"ClinVar source: `{source}`", "", f"Analyzed {len(rows)} uncertain ClinVar records; {len(high)} reached the high-priority heuristic tier.", "", "## High-priority candidates", ""]
    if high:
        lines += ["| VariationID | Protein change | Score | SIFT | PolyPhen | gnomAD AF | phyloP100way |", "|---|---|---:|---|---|---:|---:|"]
        for r in sorted(high, key=lambda x: -int(x.get("priority_score", 0))):
            lines.append(f"| {r.get('VariationID','')} | {protein_hgvs(r) or r.get('HGVS_Protein','')} | {r.get('priority_score','')} | {r.get('sift_prediction','')} | {r.get('polyphen_prediction','')} | {r.get('gnomad_af','')} | {r.get('phyloP100way','')} |")
    else:
        lines.append("No candidates reached the high-priority heuristic tier with the available annotations.")
    lines += ["", "## Important limitation", "", "This is a research triage list, not a diagnostic result. Computational predictions, conservation, and population frequency must be reviewed with ClinVar submission-level evidence, phenotype fit, segregation, functional data, and ACMG/AMP criteria."]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene", default="PAH")
    parser.add_argument("--assembly", default="GRCh38", choices=["GRCh37", "GRCh38"])
    parser.add_argument("--out", type=Path, default=Path("outputs/pah"))
    parser.add_argument("--offline-clinvar", help="local variant_summary.txt.gz for tests or reproducible reruns")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--sleep", type=float, default=0.2)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cache = args.out / "cache"
    cache.mkdir(exist_ok=True)
    source = args.offline_clinvar or CLINVAR_URL
    local = source
    if not args.offline_clinvar:
        local = args.out / "variant_summary.txt.gz"
        if not local.exists():
            request = urllib.request.Request(CLINVAR_URL, headers={"User-Agent": "rare-variant-pipeline/1.0 (research use)"})
            with urllib.request.urlopen(request, timeout=120) as response, local.open("wb") as out:
                while chunk := response.read(1024 * 1024):
                    out.write(chunk)
    rows: List[Dict[str, Any]] = []
    for row in stream_clinvar(str(local), args.gene, args.assembly):
        row.update(annotate_vep(row, cache, args.sleep))
        row.update(annotate_conservation(row, cache, args.sleep))
        row.update(annotate_gnomad(row, cache, args.sleep))
        rows.append(score(row))
        if args.limit and len(rows) >= args.limit:
            break
    fields = sorted({key for row in rows for key in row})
    with (args.out / "variants.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader(); writer.writerows(rows)
    (args.out / "run_manifest.json").write_text(json.dumps({"gene": args.gene, "assembly": args.assembly, "source": source, "records": len(rows), "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=2), encoding="utf-8")
    write_report(rows, args.out / "report.md", args.gene, source)
    print(f"Wrote {len(rows)} records to {args.out}")


if __name__ == "__main__":
    main()
