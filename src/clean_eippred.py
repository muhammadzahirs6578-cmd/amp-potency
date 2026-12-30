"""Turn the two EIPpred splits into the same flat table of E. coli MIC rows.

EIPpred records no terminus information, so both termini are written as
UNKNOWN. Pair building later skips every peptide marked UNKNOWN.

Run from the repository root:  python src/clean_eippred.py
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import attrition

IN_PATHS = [("data/raw/eippred_train.csv", "train"),
            ("data/raw/eippred_val.csv", "val")]
OUT_PATH = "data/interim/eippred_clean.csv"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 5, 50


def main():
    counts = dict(rows_in=0, bad_residue=0, bad_length=0, no_value=0, kept=0)
    rows = []

    for path, split in IN_PATHS:
        with open(path, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            # The ug/ml column name contains a Greek mu that is easy to mistype,
            # so find it by its ending instead of spelling it out.
            ugml_col = next(c for c in reader.fieldnames if c.endswith("gml"))
            for rec in reader:
                counts["rows_in"] += 1
                sequence = (rec["SEQUENCE"] or "").strip().upper()
                if not sequence or set(sequence) - STANDARD:
                    counts["bad_residue"] += 1
                    continue
                if not MIN_LEN <= len(sequence) <= MAX_LEN:
                    counts["bad_length"] += 1
                    continue
                try:
                    # EIPpred stores the negative log10, so flip the sign.
                    log10_mic = -float(rec["neg_log_mic_microM"])
                except (TypeError, ValueError):
                    counts["no_value"] += 1
                    continue

                rows.append({
                    "sequence": sequence, "nterm": "UNKNOWN", "cterm": "UNKNOWN",
                    "log10_mic_uM": round(log10_mic, 6),
                    "mic_ugml": rec[ugml_col],
                    "strain": "Escherichia coli", "medium": "",
                    "source": "EIPpred",
                    "record_id": f"eippred_{split}", "measurement_id": "",
                })
                counts["kept"] += 1

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("EIPpred cleaning")
    for key, value in counts.items():
        print(f"  {key:12s} {value}")
    print(f"  unique sequences {len({r['sequence'] for r in rows})}")
    print(f"  wrote {OUT_PATH}")

    attrition.log(
        "phase2_clean", "eippred_train+val.csv", counts["rows_in"], counts["kept"],
        "standard residues, length 5-50; termini unknown so excluded from pairs",
    )


if __name__ == "__main__":
    main()
    