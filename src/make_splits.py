"""Freeze the two train/validation/test splits before any model is written.

Run from the repository root:  python src/make_splits.py

Writes splits/split_manifest.json. Every later script reads split membership
from that file and never recomputes it.
"""
import csv
import json
import os
import random
import sys
from collections import Counter, defaultdict

from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seeding import set_seed

IN_PATH = "data/processed/pairs.csv"
OUT_PATH = "splits/split_manifest.json"
IDENTITY = 0.60
FRACTIONS = {"train": 0.70, "val": 0.15, "test": 0.15}

ALIGNER = Align.PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)


def identity(a, b):
    """Fraction of the shorter peptide that lines up as the same letter."""
    aln = ALIGNER.align(a, b)[0]
    matches = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
    return matches / min(len(a), len(b))


def cluster_sequences(sequences):
    """Greedy centroid clustering, the same idea CD-HIT uses.

    Longest sequence first. Each sequence joins the first representative it is
    at least IDENTITY identical to, or becomes a new representative itself.
    """
    order = sorted(sequences, key=lambda s: (-len(s), s))
    reps, assign = [], {}
    for seq in order:
        found = None
        for i, rep in enumerate(reps):
            if len(seq) < IDENTITY * len(rep):
                continue
            if identity(rep, seq) >= IDENTITY:
                found = i
                break
        if found is None:
            reps.append(seq)
            found = len(reps) - 1
        assign[seq] = found
    return assign, reps


def pair_key(row):
    """One stable name for a pair, the same whichever order it is written in."""
    a, b = sorted((row["seq_a"], row["seq_b"]))
    return f"{a}|{b}|{row['nterm']}|{row['cterm']}"


def greedy_assign(items, fractions):
    """Hand whole groups to splits, biggest group first, keeping the shares close."""
    total = sum(count for _, count in items)
    targets = {k: v * total for k, v in fractions.items()}
    filled = {k: 0 for k in fractions}
    placed = {}
    for name, count in sorted(items, key=lambda kv: (-kv[1], kv[0])):
        pick = min(filled, key=lambda k: (filled[k] - targets[k]) / max(targets[k], 1))
        placed[name] = pick
        filled[pick] += count
    return placed, filled


def main():
    seed = set_seed()

    with open(IN_PATH, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    sequences = {r["seq_a"] for r in rows} | {r["seq_b"] for r in rows}
    print(f"pair rows: {len(rows)}")
    print(f"unique sequences in pairs: {len(sequences)}")

    assign, reps = cluster_sequences(sequences)
    print(f"clusters at {int(IDENTITY * 100)}% identity: {len(reps)}")

    # Two clusters joined by a pair must never be split apart, or that pair
    # would have one peptide in train and the other in test. Merge them.
    parent = list(range(len(reps)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r in rows:
        ra, rb = find(assign[r["seq_a"]]), find(assign[r["seq_b"]])
        if ra != rb:
            parent[rb] = ra
    group = {seq: find(c) for seq, c in assign.items()}
    print(f"groups after merging clusters joined by a pair: {len(set(group.values()))}")

    keys = sorted({pair_key(r) for r in rows})
    pair_id = {k: i for i, k in enumerate(keys)}
    print(f"unordered pairs: {len(keys)}")

    pairs_in_group = defaultdict(set)
    for r in rows:
        pairs_in_group[group[r["seq_a"]]].add(pair_id[pair_key(r)])

    # Clustered split: whole groups of related peptides go to one side.
    placed, filled = greedy_assign(
        [(g, len(p)) for g, p in pairs_in_group.items()], FRACTIONS)
    clustered = {k: [] for k in FRACTIONS}
    for g, ids in pairs_in_group.items():
        clustered[placed[g]].extend(sorted(ids))

    # Random split: pairs scattered at random, both orders staying together.
    shuffled = list(range(len(keys)))
    random.Random(seed).shuffle(shuffled)
    n_train = round(FRACTIONS["train"] * len(shuffled))
    n_val = round(FRACTIONS["val"] * len(shuffled))
    random_split = {
        "train": sorted(shuffled[:n_train]),
        "val": sorted(shuffled[n_train:n_train + n_val]),
        "test": sorted(shuffled[n_train + n_val:]),
    }

    manifest = {
        "seed": seed,
        "identity_threshold": IDENTITY,
        "source_file": IN_PATH,
        "pair_rows": len(rows),
        "n_clusters": len(reps),
        "n_groups": len(set(group.values())),
        "pair_key_to_id": pair_id,
        "sequence_to_cluster": {s: assign[s] for s in sorted(assign)},
        "sequence_to_group": {s: group[s] for s in sorted(group)},
        "clustered_split": {k: sorted(v) for k, v in clustered.items()},
        "random_split": random_split,
    }
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)

    print()
    for name, split in (("clustered", clustered), ("random", random_split)):
        counts = {k: len(v) for k, v in split.items()}
        print(f"{name:10s} split, unordered pairs: {counts} "
              f"(rows: { {k: v * 2 for k, v in counts.items()} })")
    sizes = Counter(group.values())
    print(f"largest group holds {max(sizes.values())} peptides")
    print(f"wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
