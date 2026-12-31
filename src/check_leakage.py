"""Prove that no peptide and no cluster appears on both sides of a split.

Run from the repository root:  python src/check_leakage.py
Writes the printed evidence to logs/leakage_check.txt and exits 1 on any overlap.
"""
import csv
import json
import os
import sys
from datetime import date

PAIRS_PATH = "data/processed/pairs.csv"
MANIFEST_PATH = "splits/split_manifest.json"
OUT_PATH = "logs/leakage_check.txt"


def main():
    with open(MANIFEST_PATH, encoding="utf-8") as f:
        man = json.load(f)
    with open(PAIRS_PATH, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    key_to_id = man["pair_key_to_id"]
    seq_to_cluster = man["sequence_to_cluster"]
    seq_to_group = man["sequence_to_group"]

    def key(row):
        a, b = sorted((row["seq_a"], row["seq_b"]))
        return f"{a}|{b}|{row['nterm']}|{row['cterm']}"

    lines = [f"leakage check, {date.today().isoformat()}",
             f"manifest: {MANIFEST_PATH}", ""]
    failures = 0

    for split_name in ("clustered_split", "random_split"):
        split = man[split_name]
        members = {part: set(ids) for part, ids in split.items()}
        seqs = {part: set() for part in split}
        clusters = {part: set() for part in split}
        groups = {part: set() for part in split}
        for row in rows:
            pid = key_to_id[key(row)]
            for part in split:
                if pid in members[part]:
                    for s in (row["seq_a"], row["seq_b"]):
                        seqs[part].add(s)
                        clusters[part].add(seq_to_cluster[s])
                        groups[part].add(seq_to_group[s])

        lines.append(f"[{split_name}]")
        for part in ("train", "val", "test"):
            lines.append(f"  {part:5s} pairs {len(members[part]):5d}"
                         f"  peptides {len(seqs[part]):5d}"
                         f"  clusters {len(clusters[part]):4d}"
                         f"  groups {len(groups[part]):4d}")
        covered = set().union(*members.values())
        lines.append(f"  every pair placed exactly once: "
                     f"{len(covered) == len(key_to_id)} "
                     f"({len(covered)} of {len(key_to_id)})")
        for a, b in (("train", "test"), ("train", "val"), ("val", "test")):
            for label, table in (("peptide", seqs), ("cluster", clusters), ("group", groups)):
                shared = table[a] & table[b]
                # Only the clustered split has to be clean. The random split is
                # supposed to leak: showing how much is the point of keeping it.
                if split_name == "clustered_split":
                    note = "" if not shared else "   <-- LEAK"
                    if shared:
                        failures += 1
                else:
                    note = "  (leak by design, this is the comparison split)" if shared else ""
                lines.append(f"  {a:5s} vs {b:5s} shared {label:7s}: "
                             f"{len(shared)}{note}")
        lines.append("")

    lines.append(f"FAIL count (clustered split overlaps that must be zero): {failures}")
    text = "\n".join(lines)
    print(text)
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write(text + "\n")
    print(f"\nwrote {OUT_PATH}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
