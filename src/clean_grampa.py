"""Turn the raw GRAMPA CSV into the same flat table of E. coli MIC rows.

Run from the repository root:  python src/clean_grampa.py
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import attrition

IN_PATH = "data/raw/grampa.csv"
OUT_PATH = "data/interim/grampa_clean.csv"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 5, 50

# Only these four modification strings name a terminus we can match exactly.
# Everything else is dropped: disulfides, unusual acids, fatty-acid tails and
# free-text notes cannot be lined up between two peptides.
ALLOWED_MODS = {
    "[]": ("FREE", "FREE"),
    "[C-Terminus: AMD]": ("FREE", "AMD"),
    "[N-Terminus: ACT]": ("ACT", "FREE"),
    "[N-Terminus: ACT, C-Terminus: AMD]": ("ACT", "AMD"),
}


def main():
    counts = dict(ecoli_rows=0, bad_mod=0, bad_residue=0,
                  bad_length=0, no_value=0, kept=0)
    rows = []

    with open(IN_PATH, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            # Exact match. 'E. coli' only, never 'Y. enterocolitica'.
            if (rec["bacterium"] or "").strip() != "E. coli":
                continue
            counts["ecoli_rows"] += 1

            mods = (rec["modifications"] or "").strip()
            if mods not in ALLOWED_MODS:
                counts["bad_mod"] += 1
                continue
            nterm, cterm = ALLOWED_MODS[mods]

            sequence = (rec["sequence"] or "").strip().upper()
            if not sequence or set(sequence) - STANDARD:
                counts["bad_residue"] += 1
                continue
            if not MIN_LEN <= len(sequence) <= MAX_LEN:
                counts["bad_length"] += 1
                continue
            try:
                # GRAMPA stores log10 of MIC in micromolar already.
                log10_mic = float(rec["value"])
            except (TypeError, ValueError):
                counts["no_value"] += 1
                continue

            rows.append({
                "sequence": sequence, "nterm": nterm, "cterm": cterm,
                "log10_mic_uM": round(log10_mic, 6),
                "mic_ugml": "",
                "strain": (rec["strain"] or "").strip() or "Escherichia coli",
                "medium": "", "source": "GRAMPA",
                "record_id": rec[""], "measurement_id": rec["url_source"],
            })
            counts["kept"] += 1

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print("GRAMPA cleaning")
    for key, value in counts.items():
        print(f"  {key:12s} {value}")
    unique = len({(r["sequence"], r["nterm"], r["cterm"]) for r in rows})
    print(f"  unique peptides {unique}")
    print(f"  wrote {OUT_PATH}")

    attrition.log(
        "phase2_clean", "grampa.csv", counts["ecoli_rows"], counts["kept"],
        "E. coli exact match, four allowed terminus patterns, length 5-50",
    )


if __name__ == "__main__":
    main()