"""Turn the raw DBAASP JSON into one flat table of E. coli MIC rows.

Run from the repository root:  python src/clean_dbaasp.py
"""
import csv
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from units import ugml_to_uM
import attrition

IN_PATH = "data/raw/dbaasp_ecoli.json"
OUT_PATH = "data/interim/dbaasp_clean.csv"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 5, 50


def is_ecoli(name):
    """True only for Escherichia coli.

    A plain 'coli' in name search also matches Yersinia enterocolitica,
    which is a different bacterium. Matching the start of the name avoids that.
    """
    return str(name or "").strip().lower().startswith("escherichia coli")


def term_name(value):
    """Return the terminus name, or FREE when the terminus is unmodified."""
    if isinstance(value, dict):
        value = value.get("name")
    value = (value or "").strip()
    return value if value else "FREE"


def main():
    with open(IN_PATH, encoding="utf-8") as f:
        records = json.load(f)

    counts = dict(ecoli_rows=0, not_mic=0, no_unit=0, unusual_aa=0,
                  bad_residue=0, bad_length=0, no_value=0, kept=0)
    rows = []

    for rec in records:
        sequence = (rec.get("sequence") or "").strip().upper()
        nterm = term_name(rec.get("nTerminus"))
        cterm = term_name(rec.get("cTerminus"))
        has_unusual = bool(rec.get("unusualAminoAcids"))

        for act in rec.get("targetActivities") or []:
            species = act.get("targetSpecies")
            species = species.get("name") if isinstance(species, dict) else species
            if not is_ecoli(species):
                continue
            counts["ecoli_rows"] += 1

            if act.get("activityMeasureValue") != "MIC":
                counts["not_mic"] += 1
                continue
            unit = act.get("unit")
            unit = unit.get("name") if isinstance(unit, dict) else unit
            if not unit:
                counts["no_unit"] += 1
                continue
            if has_unusual:
                counts["unusual_aa"] += 1
                continue
            if not sequence or set(sequence) - STANDARD:
                counts["bad_residue"] += 1
                continue
            if not MIN_LEN <= len(sequence) <= MAX_LEN:
                counts["bad_length"] += 1
                continue
            try:
                mic_ugml = float(act.get("activity"))
            except (TypeError, ValueError):
                counts["no_value"] += 1
                continue
            if mic_ugml <= 0:
                counts["no_value"] += 1
                continue

            mic_uM = ugml_to_uM(mic_ugml, sequence)
            medium = act.get("medium")
            medium = medium.get("name") if isinstance(medium, dict) else medium
            rows.append({
                "sequence": sequence, "nterm": nterm, "cterm": cterm,
                "log10_mic_uM": round(math.log10(mic_uM), 6),
                "mic_ugml": mic_ugml,
                "strain": str(species).strip(), "medium": medium or "",
                "source": "DBAASP",
                "record_id": rec.get("id"), "measurement_id": act.get("id"),
            })
            counts["kept"] += 1

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("DBAASP cleaning")
    for key, value in counts.items():
        print(f"  {key:12s} {value}")
    unique = len({(r["sequence"], r["nterm"], r["cterm"]) for r in rows})
    print(f"  unique peptides {unique}")
    print(f"  wrote {OUT_PATH}")

    attrition.log(
        "phase2_clean", "dbaasp_ecoli.json", counts["ecoli_rows"], counts["kept"],
        "MIC only, known unit, standard residues, length 5-50, no unusual amino acids",
    )


if __name__ == "__main__":
    main()