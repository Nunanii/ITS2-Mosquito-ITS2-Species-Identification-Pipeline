#!/usr/bin/env python3
"""
assess_confidence.py

Reads BLAST results and QC metrics for one barcode, applies Culicidae ITS2
identification thresholds, and writes a summary TSV + CSV.

ITS2 identity thresholds (stricter than COI/Cytb because ITS2 is highly
variable within Culicidae — small gaps between species are meaningful):
  ≥ 99 %  → species-level identification
  95–98 % → genus-level only (ITS2 does not resolve further at this identity)
  < 95 %  → low confidence / no reliable call

Confidence levels:
  HIGH_CONFIDENCE           — top hit ≥ 99 %, gap to 2nd hit ≥ 2 %
  AMBIGUOUS_SIBLING_SPECIES — top hit ≥ 99 %, gap < 2 %, same genus
                              (e.g. An. gambiae vs An. coluzzii)
  AMBIGUOUS_MULTIPLE_GENERA — top hit ≥ 99 %, gap < 2 %, different genera
  GENUS_LEVEL_ONLY          — top hit 95–98 %
  LOW_CONFIDENCE            — top hit < 95 %
  NO_HIT                    — no BLAST results
"""

import argparse
import re
import sys


def parse_qc(path: str) -> dict:
    qc = {}
    try:
        for line in open(path):
            line = line.strip()
            if "=" in line:
                k, v = line.split("=", 1)
                qc[k.strip()] = v.strip()
    except Exception:
        pass
    return qc


def parse_blast(path: str) -> list[dict]:
    hits = []
    try:
        for line in open(path):
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            hits.append({
                "accession": parts[1],
                "pident":    float(parts[2]),
                "evalue":    parts[6],
                "score":     parts[7],
                "title":     parts[8],
            })
    except Exception:
        pass
    return hits


def parse_species(title: str) -> str:
    """Extract genus + species from a GenBank title string."""
    m = re.search(
        r'(Anopheles|Aedes|Culex|Mansonia|Coquillettidia|Uranotaenia)'
        r'\s+([a-z]+)',
        title,
    )
    return f"{m.group(1)} {m.group(2)}" if m else title[:50]


def assess_confidence(top_id: float, sec_id: float,
                      top_sp: str, sec_sp: str,
                      min_id_species: float, min_id_genus: float,
                      gap: float) -> str:
    if top_id == 0:
        return "NO_HIT"
    if top_id >= min_id_species:
        actual_gap = top_id - sec_id
        if actual_gap >= gap:
            return "HIGH_CONFIDENCE"
        # Narrow gap — check if the ambiguity is within the same genus
        top_genus = top_sp.split()[0] if top_sp != "Unknown" else ""
        sec_genus = sec_sp.split()[0] if sec_sp not in ("Unknown", "-") else ""
        if top_genus and sec_genus and top_genus == sec_genus:
            return "AMBIGUOUS_SIBLING_SPECIES"
        return "AMBIGUOUS_MULTIPLE_GENERA"
    if top_id >= min_id_genus:
        return "GENUS_LEVEL_ONLY"
    return "LOW_CONFIDENCE"


def evaluate_qc(qc: dict, args) -> tuple[str, str]:
    """Return (verdict, reasons) — verdict is PASS / WARN / FAIL."""
    def f(key, default=0.0):
        try:
            return float(re.search(r"[\d.]+", str(qc.get(key, default))).group())
        except Exception:
            return default

    status    = qc.get("consensus_status", "UNKNOWN")
    depth     = f("mean_depth")
    pct_n     = f("pct_n", 100.0)
    con_len   = int(f("consensus_length"))
    map_rate  = f("map_rate")
    top_id    = f("top_identity")
    sec_id    = f("second_identity")

    fails = []
    warns = []

    if status in ("EMPTY", "NO_MAP", "UNKNOWN"):
        fails.append("no_consensus")
    if depth < args.qc_min_depth:
        fails.append(f"low_depth_{depth:.0f}x")
    if pct_n > args.qc_max_pct_n:
        fails.append(f"high_N_{pct_n:.0f}pct")
    if con_len < args.qc_min_len:
        fails.append(f"short_{con_len}bp")
    elif con_len > args.qc_max_len:
        fails.append(f"long_{con_len}bp")

    if 0 < map_rate < args.qc_min_map_rate:
        warns.append(f"low_map_rate_{map_rate:.0f}pct")
    if 0 < top_id < args.min_id_species:
        warns.append(f"below_species_threshold_{top_id:.1f}pct")
    if top_id > 0 and (top_id - sec_id) < args.gap:
        warns.append(f"narrow_gap_{top_id - sec_id:.1f}pct")

    if fails:
        return "FAIL", ",".join(fails)
    if warns:
        return "WARN", ",".join(warns)
    return "PASS", "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--barcode",          required=True)
    ap.add_argument("--blast",            required=True)
    ap.add_argument("--qc",               required=True)
    ap.add_argument("--min-id-species",   type=float, default=99.0)
    ap.add_argument("--min-id-genus",     type=float, default=95.0)
    ap.add_argument("--gap",              type=float, default=2.0)
    ap.add_argument("--qc-min-depth",     type=float, default=20.0)
    ap.add_argument("--qc-max-pct-n",     type=float, default=10.0)
    ap.add_argument("--qc-min-len",       type=int,   default=300)
    ap.add_argument("--qc-max-len",       type=int,   default=700)
    ap.add_argument("--qc-min-map-rate",  type=float, default=70.0)
    ap.add_argument("--out-tsv",          required=True)
    ap.add_argument("--out-csv",          required=True)
    args = ap.parse_args()

    qc   = parse_qc(args.qc)
    hits = parse_blast(args.blast)

    top = hits[0] if hits else None
    sec = hits[1] if len(hits) > 1 else None

    top_id  = top["pident"] if top else 0.0
    sec_id  = sec["pident"] if sec else 0.0
    top_sp  = parse_species(top["title"]) if top else "-"
    sec_sp  = parse_species(sec["title"]) if sec else "-"
    top_acc = top["accession"] if top else "-"
    top_eval = top["evalue"] if top else "-"

    conf = assess_confidence(top_id, sec_id, top_sp, sec_sp,
                             args.min_id_species, args.min_id_genus, args.gap)

    # Store results back in qc dict for the QC evaluator
    qc["top_identity"]   = str(top_id)
    qc["second_identity"] = str(sec_id)

    verdict, reasons = evaluate_qc(qc, args)

    # Pull remaining QC fields for the output row
    def qf(key, default="NA"):
        return qc.get(key, default)

    header = (
        "Barcode\tTop_Species\tTop_Identity_Pct\tTop_Accession\tTop_Evalue\t"
        "2nd_Species\t2nd_Identity_Pct\tConfidence\t"
        "Best_Ref\tMean_Depth\tMap_Rate\tConsensus_bp\tPct_N\t"
        "QC_Verdict\tQC_Reasons\n"
    )
    row = (
        f"{args.barcode}\t{top_sp}\t{top_id:.1f}\t{top_acc}\t{top_eval}\t"
        f"{sec_sp}\t{sec_id:.1f}\t{conf}\t"
        f"{qf('best_ref')}\t{qf('mean_depth')}\t{qf('map_rate')}\t"
        f"{qf('consensus_length')}\t{qf('pct_n')}\t"
        f"{verdict}\t{reasons}\n"
    )

    with open(args.out_tsv, "w") as f:
        f.write(header + row)

    # CSV version — wrap string fields in quotes
    csv_header = header.replace("\t", ",")
    fields = row.strip().split("\t")
    csv_row = ",".join(
        f'"{v}"' if not re.match(r'^[\d.eE+-]+$', v) else v
        for v in fields
    ) + "\n"
    with open(args.out_csv, "w") as f:
        f.write(csv_header + csv_row)

    print(f"  {args.barcode}: {top_sp} ({top_id:.1f}%) [{conf}] — QC: {verdict}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
