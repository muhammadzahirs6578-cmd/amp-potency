"""Merge the three cleaned tables into one row per peptide.

Run from the repository root:  python src/merge_mic.py
"""
import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import attrition

IN_PATHS = ["data/interim/dbaasp_clean.csv",
            "data/interim/grampa_clean.csv",
            "data/interim/eippred_clean.csv"]
OUT_PATH = "data/processed/mic_clean.csv"
REPEATS_PATH = "data/processed/repeats.csv"


def main():
    measurements = []
    seen = set()
    duplicates = 0

    for path in IN_PATHS:
        with open(path, newline="", encoding="utf-8") as f:
            for rec in csv.DictReader(f):
                # GRAMPA re-publishes many DBAASP measurements. The same
                # peptide with the same value is one measurement, not two.
                key = (rec["sequence"], rec["nterm"], rec["cterm"],
                       round(float(rec["log10_mic_uM"]), 3))
                if key in seen:
                    duplicates += 1
                    continue
                seen.add(key)
                measurements.append(rec)

    groups = {}
    for rec in measurements:
        groups.setdefault((rec["sequence"], rec["nterm"], rec["cterm"]), []).append(rec)

    rows, repeats = [], []
    for (sequence, nterm, cterm), group in sorted(groups.items()):
        values = [float(r["log10_mic_uM"]) for r in group]
        sources = sorted({r["source"] for r in group})
        spread = round(max(values) - min(values), 6) if len(values) > 1 else 0.0
        rows.append({
            "sequence": sequence, "nterm": nterm, "cterm": cterm,
            "length": len(sequence),
            "log10_mic_uM": round(statistics.median(values), 6),
            "n_measurements": len(values),
            "spread_log10": spread,
            "sources": "|".join(sources),
            "termini_known": int(nterm != "UNKNOWN" and cterm != "UNKNOWN"),
        })
        if len(values) >= 2:
            repeats.append({
                "sequence": sequence, "nterm": nterm, "cterm": cterm,
                "n_measurements": len(values),
                "values": "|".join(f"{v:.4f}" for v in sorted(values)),
                "spread_log10": spread,
                "sources": "|".join(sources),
            })

    for path, data in ((OUT_PATH, rows), (REPEATS_PATH, repeats)):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0].keys()))
            writer.writeheader()
            writer.writerows(data)

    read_total = len(measurements) + duplicates
    print("Merge")
    print(f"  measurements read       {read_total}")
    print(f"  cross-source duplicates {duplicates}")
    print(f"  measurements kept       {len(measurements)}")
    print(f"  unique peptides         {len(rows)}")
    print(f"  termini known           {sum(r['termini_known'] for r in rows)}")
    print(f"  repeat-measured         {len(repeats)}")
    print(f"  median spread (log10)   "
          f"{statistics.median([r['spread_log10'] for r in repeats]):.4f}")
    print(f"  wrote {OUT_PATH}")
    print(f"  wrote {REPEATS_PATH}")

    attrition.log("phase2_merge", "three cleaned tables", read_total, len(rows),
                  f"{duplicates} cross-source duplicate measurements removed; "
                  f"median taken per peptide; {len(repeats)} peptides repeat-measured")


if __name__ == "__main__":
    main()