"""Build the pair dataset: peptides differing by one or two substitutions.

Run from the repository root:  python src/build_pairs.py
Exits with code 1 if fewer than 1,500 unordered pairs are found.
"""
import csv
import os
import sys
from itertools import combinations

import yaml
from Bio.Align import substitution_matrices

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import attrition

IN_PATH = "data/processed/mic_clean.csv"
OUT_PATH = "data/processed/pairs.csv"
SEEDS_PATH = "config/seeds.yaml"
MAX_SUBS = 2
MIN_SIM = 0.9
GATE = 1500

BLOSUM62 = substitution_matrices.load("BLOSUM62")


def self_score(sequence):
    """Score of a sequence against itself. This is the 1.0 mark."""
    return sum(BLOSUM62[a][a] for a in sequence)


def pair_score(a, b):
    """Summed BLOSUM62 score, position by position."""
    return sum(BLOSUM62[x][y] for x, y in zip(a, b))


def main():
    with open(SEEDS_PATH, encoding="utf-8") as f:
        seed = yaml.safe_load(f)["seed"]
    print(f"seed read from {SEEDS_PATH}: {seed}")

    peptides = []
    skipped_unknown = 0
    with open(IN_PATH, newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            if rec["termini_known"] != "1":
                skipped_unknown += 1
                continue
            peptides.append({
                "sequence": rec["sequence"], "nterm": rec["nterm"],
                "cterm": rec["cterm"], "length": int(rec["length"]),
                "y": float(rec["log10_mic_uM"]),
                "n": int(rec["n_measurements"]),
            })
    print(f"peptides with known termini: {len(peptides)}")
    print(f"peptides skipped (unknown termini): {skipped_unknown}")

    # Two peptides can only pair if they are the same length and carry the
    # same termini, so group on that first and compare only inside a group.
    groups = {}
    for pep in peptides:
        groups.setdefault((pep["length"], pep["nterm"], pep["cterm"]), []).append(pep)
    print(f"groups (length plus termini): {len(groups)}")
    print(f"largest group: {max(len(v) for v in groups.values())}")

    compared = 0
    unordered = []
    sub_counts = {1: 0, 2: 0}

    for members in groups.values():
        if len(members) < 2:
            continue
        selfs = {p["sequence"]: self_score(p["sequence"]) for p in members}
        for a, b in combinations(members, 2):
            compared += 1
            seq_a, seq_b = a["sequence"], b["sequence"]
            n_subs = sum(1 for x, y in zip(seq_a, seq_b) if x != y)
            if n_subs == 0 or n_subs > MAX_SUBS:
                continue
            # The score is divided by the FIRST peptide's self-score, so it
            # differs by direction. Both directions must clear the cut, or a
            # pair could be stored one way round with a similarity below 0.9.
            raw = pair_score(seq_a, seq_b)
            if min(raw / selfs[seq_a], raw / selfs[seq_b]) < MIN_SIM:
                continue
            sub_counts[n_subs] += 1
            unordered.append((a, b, n_subs))

    rows = []
    for a, b, n_subs in unordered:
        for first, second in ((a, b), (b, a)):
            seq_1, seq_2 = first["sequence"], second["sequence"]
            mutations = ";".join(
                f"{x}{i + 1}{y}"
                for i, (x, y) in enumerate(zip(seq_1, seq_2)) if x != y
            )
            rows.append({
                "seq_a": seq_1, "seq_b": seq_2,
                "nterm": first["nterm"], "cterm": first["cterm"],
                "length": first["length"], "n_subs": n_subs,
                "mutations": mutations,
                "blosum_sim": round(pair_score(seq_1, seq_2) / self_score(seq_1), 6),
                "y_a": first["y"], "y_b": second["y"],
                "delta_log10_mic": round(second["y"] - first["y"], 6),
                "n_meas_a": first["n"], "n_meas_b": second["n"],
            })

    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"comparisons made:        {compared}")
    print(f"unordered pairs kept:    {len(unordered)} "
          f"(1 substitution: {sub_counts[1]}, 2 substitutions: {sub_counts[2]})")
    print(f"rows written both ways:  {len(rows)}")
    print(f"wrote {OUT_PATH}")

    attrition.log("phase2_pairs", "mic_clean.csv", len(peptides), len(unordered),
                  f"unordered pairs, 1-2 substitutions, BLOSUM62 similarity >= {MIN_SIM}, "
                  f"matching termini; written to {OUT_PATH} in both orders")

    print()
    if len(unordered) >= GATE:
        print(f"GO - {len(unordered)} unordered pairs, gate is {GATE}.")
    else:
        print(f"NO-GO - {len(unordered)} unordered pairs, gate is {GATE}.")
        sys.exit(1)


if __name__ == "__main__":
    main()