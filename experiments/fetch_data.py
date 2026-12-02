"""Download versioned public references; raw data are deliberately not redistributed."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
SOURCES = [
    {"file": "stra_eval.zip", "url": "https://pbwww.services.came.sbg.ac.at/RSA/download/stra_eval.zip", "dataset": "SISY pairwise and RIPC reference alignments", "documentation": "https://pbwww.services.came.sbg.ac.at/?page_id=154"},
    {"file": "NC_001416.1.fasta", "url": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001416.1&rettype=fasta&retmode=text", "dataset": "Enterobacteria phage lambda RefSeq NC_001416.1", "documentation": "https://www.ncbi.nlm.nih.gov/nuccore/NC_001416.1"},
    {"file": "NC_001604.1.fasta", "url": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001604.1&rettype=fasta&retmode=text", "dataset": "Enterobacteria phage T7 RefSeq NC_001604.1", "documentation": "https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1"},
]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    raw = ROOT / "data" / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    manifest = []
    prior_path = ROOT / "data" / "sources.json"
    prior = {s["file"]:s for s in json.loads(prior_path.read_text())["sources"]} if prior_path.exists() else {}
    for source in SOURCES:
        target = raw / source["file"]
        if not target.exists() or args.refresh:
            request = urllib.request.Request(source["url"], headers={"User-Agent":"linear-space-alignment-research/1.0"})
            with urllib.request.urlopen(request, timeout=120) as response:
                content = response.read()
            target.write_bytes(content)
        content = target.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        if source["file"] in prior and digest != prior[source["file"]]["sha256"]:
            raise RuntimeError(f"Source changed: {source['file']}. Review before replacing the recorded checksum.")
        manifest.append(dict(source, sha256=digest, bytes=len(content)))
        print(source["file"], len(content), digest)
    prior_path.write_text(json.dumps({"retrieved_on":"2026-12-01", "sources":manifest}, indent=2)+"\n")

if __name__ == "__main__":
    main()
