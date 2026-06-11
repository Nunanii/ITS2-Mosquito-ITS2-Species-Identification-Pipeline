#!/usr/bin/env python3
"""
run_blast.py

Submits a consensus FASTA to NCBI remote BLAST (blastn vs nt),
polls until results are ready, parses the top hits, and writes a TSV.

Why remote BLAST and not a local database:
  nt is ~4 TB and changes monthly.  Keeping it current on local storage
  is a real overhead, and stale sequences give wrong IDs.  Our target is
  Culicidae ITS2, so the search space is small enough that remote latency
  (1–3 min per job) is acceptable.

Output TSV columns:
  query_name  accession  pct_identity  0  0  0  evalue  score  title

  The three zeros are placeholder fields to keep the output compatible
  with standard BLAST tabular format (outfmt 6).
"""

import argparse
import re
import sys
import time
import urllib.parse
import urllib.request

BLAST_BASE = "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi"


def submit_blast(fasta: str, args) -> tuple[str, int]:
    """Submit the BLAST job and return (RID, estimated_wait_seconds)."""
    params = urllib.parse.urlencode({
        "CMD":          "Put",
        "PROGRAM":      "blastn",
        "DATABASE":     "nt",
        "QUERY":        fasta,
        "ENTREZ_QUERY": args.entrez,
        "EXPECT":       args.evalue,
        "PERC_IDENT":   args.perc_id,
        "HITLIST_SIZE": args.max_hits,
        "FORMAT_TYPE":  "Text",
    }).encode()

    req = urllib.request.Request(
        BLAST_BASE, data=params,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        html = r.read().decode()

    rid_m  = re.search(r"RID = (\w+)", html)
    rtoe_m = re.search(r"RTOE = (\d+)", html)

    if not rid_m:
        raise RuntimeError("No RID in BLAST submit response — server may be overloaded")

    rid  = rid_m.group(1)
    wait = int(rtoe_m.group(1)) if rtoe_m else 30
    return rid, wait


def poll_blast(rid: str) -> str:
    """Poll until the job is READY, then return the raw text output."""
    for attempt in range(40):
        poll = urllib.parse.urlencode({
            "CMD":           "Get",
            "RID":           rid,
            "FORMAT_TYPE":   "Text",
            "FORMAT_OBJECT": "Alignment",
        })
        try:
            with urllib.request.urlopen(
                f"{BLAST_BASE}?{poll}", timeout=60
            ) as r:
                raw = r.read().decode()
        except Exception as e:
            print(f"    Poll error (attempt {attempt + 1}): {e}", file=sys.stderr)
            time.sleep(15)
            continue

        st_m = re.search(r"Status=(\w+)", raw)
        st   = st_m.group(1) if st_m else "UNKNOWN"

        if st == "WAITING":
            print(f"    Still waiting (attempt {attempt + 1}/40)...", file=sys.stderr)
            time.sleep(15)
        elif st == "FAILED":
            raise RuntimeError("BLAST job failed on the NCBI server side")
        elif st == "READY":
            return raw
        else:
            time.sleep(15)

    raise TimeoutError(f"BLAST job {rid} did not finish within 10 minutes")


def parse_hits(raw: str) -> list[dict]:
    """
    Extract hits from BLAST text output.

    The text output has two sections:
      1. Summary table — one line per hit with max identity %
      2. Alignment blocks — exact Identities = N/M (X%)

    The exact % from alignment blocks is more accurate than the rounded
    summary table value, so we prefer it where available.
    """
    hits = []
    in_summary = False

    for line in raw.split("\n"):
        if "Sequences producing significant alignments" in line:
            in_summary = True
            continue
        if in_summary:
            if line.strip() in ("", "ALIGNMENTS"):
                if hits:
                    break
                continue
            m = re.match(
                r'^(\S+)\s+(.+?)\s{2,}(\d+)\s+(\S+)\s+(\d+)%\s*$',
                line,
            )
            if m:
                hits.append({
                    "accession": m.group(1),
                    "title":     m.group(2).strip(),
                    "score":     int(m.group(3)),
                    "evalue":    m.group(4),
                    "max_ident": int(m.group(5)),
                })

    # Overwrite rounded summary % with exact % from alignment blocks
    exact_ids = re.findall(r"Identities = \d+/\d+ \((\d+)%\)", raw)
    for i, pct in enumerate(exact_ids):
        if i < len(hits):
            hits[i]["identity_pct"] = float(pct)

    return hits


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--query",        required=True,  help="Input FASTA file")
    ap.add_argument("--out",          required=True,  help="Output TSV file")
    ap.add_argument("--evalue",       default="1e-30")
    ap.add_argument("--perc-id",      default="85")
    ap.add_argument("--max-hits",     default="10")
    ap.add_argument("--entrez",       default="Culicidae[Organism]")
    ap.add_argument("--max-attempts", default=3, type=int)
    args = ap.parse_args()

    try:
        fasta = open(args.query).read()
    except Exception as e:
        print(f"ERROR: cannot read query file: {e}", file=sys.stderr)
        sys.exit(1)

    query_name = fasta.split("\n")[0].lstrip(">").split()[0]

    for attempt in range(1, args.max_attempts + 1):
        print(f"    [BLAST] Attempt {attempt}/{args.max_attempts}...", file=sys.stderr)
        try:
            rid, wait = submit_blast(fasta, args)
            print(f"    RID={rid} — server estimates {wait}s...", file=sys.stderr)
            time.sleep(wait)

            raw  = poll_blast(rid)
            hits = parse_hits(raw)

            if not hits:
                print("    No hits returned by NCBI", file=sys.stderr)
                open(args.out, "w").close()
                sys.exit(0)

            with open(args.out, "w") as out:
                for h in hits:
                    pident = h.get("identity_pct", float(h["max_ident"]))
                    out.write(
                        f"{query_name}\t{h['accession']}\t{pident:.1f}\t"
                        f"0\t0\t0\t{h['evalue']}\t{h['score']}\t{h['title']}\n"
                    )
                    print(f"      Hit: {h['title'][:70]} ({pident:.1f}%)",
                          file=sys.stderr)

            print(f"      ✓ {len(hits)} hits written to {args.out}", file=sys.stderr)
            sys.exit(0)

        except Exception as e:
            print(f"    Attempt {attempt} failed: {e}", file=sys.stderr)
            if attempt < args.max_attempts:
                print("    Waiting 30s before retry...", file=sys.stderr)
                time.sleep(30)

    print(f"    ✗ BLAST failed after {args.max_attempts} attempts", file=sys.stderr)
    sys.exit(1)


if __name__ == "__main__":
    main()
