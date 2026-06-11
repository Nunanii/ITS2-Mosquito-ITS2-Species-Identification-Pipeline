#!/usr/bin/env python3
"""
build_reference_db.py

Downloads ITS2 sequences for West African Culicidae from NCBI Entrez and
writes a multi-FASTA used for competitive read mapping.

This reference is NOT used for final species identification — BLAST against
the full nt database does that.  We just need sequences close enough to each
target species so that reads map cleanly and a consensus can be called.

Species list covers the major malaria vectors and nuisance mosquitoes
documented in West Africa (Townzen et al. 2008; Gillies & Coetzee 1987).
"""

import argparse
import json
import os
import time
import textwrap
import urllib.parse
import urllib.request

# ---------------------------------------------------------------------------
# Species list — broad enough to cover any West African Culicidae sample.
# Tuple format: (scientific_name, short_label_prefix, max_sequences_to_fetch)
# ---------------------------------------------------------------------------
SPECIES = [
    # Anopheles gambiae complex — primary malaria vectors in West Africa
    ("Anopheles gambiae",         "An_gambiae_ss",       4),
    ("Anopheles coluzzii",        "An_coluzzii",         4),
    ("Anopheles arabiensis",      "An_arabiensis",       4),
    ("Anopheles melas",           "An_melas",            3),
    ("Anopheles merus",           "An_merus",            3),
    # Anopheles funestus complex — second most important malaria vector
    ("Anopheles funestus",        "An_funestus",         4),
    ("Anopheles rivulorum",       "An_rivulorum",        3),
    ("Anopheles leesoni",         "An_leesoni",          2),
    ("Anopheles parensis",        "An_parensis",         2),
    # Other Anopheles present in the region
    ("Anopheles nili",            "An_nili",             2),
    ("Anopheles moucheti",        "An_moucheti",         2),
    ("Anopheles pharoensis",      "An_pharoensis",       2),
    ("Anopheles coustani",        "An_coustani",         2),
    # Aedes — vectors of dengue, yellow fever, Zika
    ("Aedes aegypti",             "Ae_aegypti",          3),
    ("Aedes albopictus",          "Ae_albopictus",       3),
    ("Aedes vittatus",            "Ae_vittatus",         2),
    # Culex — vectors of West Nile virus and filariasis
    ("Culex quinquefasciatus",    "Cx_quinquefasciatus", 3),
    ("Culex pipiens",             "Cx_pipiens",          3),
    # Mansonia — vectors of lymphatic filariasis
    ("Mansonia africana",         "Ma_africana",         2),
    ("Mansonia uniformis",        "Ma_uniformis",        2),
]

# Guard against the shell no-op "true" being exported as the key value
# when no API key is configured (a Nextflow ternary edge case)
_raw_key = os.environ.get("NCBI_API_KEY", "")
API_KEY = "" if _raw_key.lower() in ("true", "false", "none", "null", "") else _raw_key


def build_params(base: dict) -> str:
    return urllib.parse.urlencode(base)


def search(organism: str, max_results: int) -> list:
    # Single [All Fields] term avoids HTTP 400 errors caused by multi-term
    # compound queries (same Entrez quirk as COI/Cytb searches).
    query = f'"{organism}"[Organism] AND ITS2[All Fields]'
    params = {
        "db": "nucleotide", "term": query,
        "retmax": max_results, "retmode": "json",
    }
    if API_KEY:
        params["api_key"] = API_KEY
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
           + build_params(params))
    try:
        req = urllib.request.Request(
            url, headers={"User-Agent": "ITS2Pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            return (json.loads(r.read().decode())
                    .get("esearchresult", {})
                    .get("idlist", []))
    except Exception as e:
        print(f"  Search error {organism}: {e}")
        return []


def fetch(uid: str, label: str, out) -> bool:
    params = {
        "db": "nuccore", "id": uid,
        "rettype": "fasta", "retmode": "text",
    }
    if API_KEY:
        params["api_key"] = API_KEY
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           + build_params(params))
    try:
        req = urllib.request.Request(
            url, headers={"User-Agent": "ITS2Pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            seq = r.read().decode()
        if not seq.strip().startswith(">"):
            return False
        lines = seq.strip().split("\n")
        sequence = "".join(lines[1:]).replace(" ", "")
        # Write with consistent 60-char line width so samtools faidx can index
        out.write(f">{label}\n")
        for chunk in textwrap.wrap(sequence, width=60):
            out.write(chunk + "\n")
        out.write("\n")
        return True
    except Exception as e:
        print(f"  Fetch error {label}: {e}")
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, help="Output FASTA path")
    args = ap.parse_args()

    if API_KEY:
        print("  Downloading ITS2 references from NCBI (with API key)...")
    else:
        print("  Downloading ITS2 references from NCBI (anonymous access)...")

    seen = set()
    total = 0

    with open(args.out, "w") as out:
        for organism, prefix, maxn in SPECIES:
            print(f"  Fetching: {organism}...")
            uids = search(organism, maxn)
            time.sleep(0.12)

            if not uids:
                print(f"    ⚠ No ITS2 records found for {organism}")
                continue

            written = 0
            for i, uid in enumerate(uids):
                if uid in seen:
                    continue
                seen.add(uid)
                label = prefix if i == 0 else f"{prefix}_{i + 1}"
                if fetch(uid, label, out):
                    written += 1
                    total += 1
                time.sleep(0.10)

            print(f"    ✓ {written} sequences written")

    print(f"\n  Total: {total} reference sequences → {args.out}")

    if total == 0:
        print("\nERROR: No ITS2 sequences were downloaded.")
        print("  Possible causes:")
        print("    - No network access to NCBI")
        print("    - NCBI Entrez returned errors for all species queries")
        print("  samtools faidx will fail on an empty FASTA — aborting now.")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
