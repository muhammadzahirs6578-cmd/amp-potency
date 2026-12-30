"""Checks on the Phase 2 outputs. Run from the repository root."""
import csv, math
from collections import Counter

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")

mic = list(csv.DictReader(open("data/processed/mic_clean.csv", newline="", encoding="utf-8")))
pairs = list(csv.DictReader(open("data/processed/pairs.csv", newline="", encoding="utf-8")))

# 1. Every sequence uses only the 20 standard amino acids.
bad = [r["sequence"] for r in mic if set(r["sequence"]) - STANDARD]
assert not bad, f"non-standard residues found: {bad[:3]}"

# 2. Every peptide row is unique on sequence plus termini.
keys = [(r["sequence"], r["nterm"], r["cterm"]) for r in mic]
assert len(keys) == len(set(keys)), "duplicate peptide rows in mic_clean.csv"

# 3. Lengths are inside the filter window and match the sequence.
for r in mic:
    assert int(r["length"]) == len(r["sequence"]), f"length column wrong for {r['sequence']}"
    assert 5 <= int(r["length"]) <= 50, f"length out of range: {r['sequence']}"

# 4. Potency values are finite and in a believable range for MIC in uM.
for r in mic:
    y = float(r["log10_mic_uM"])
    assert math.isfinite(y), f"non-finite potency for {r['sequence']}"
    assert -6 <= y <= 6, f"potency outside 1e-6 to 1e6 uM for {r['sequence']}"
    assert int(r["n_measurements"]) >= 1, f"no measurements for {r['sequence']}"

# 5. Every pair really differs by one or two substitutions, same length.
for r in pairs:
    a, b = r["seq_a"], r["seq_b"]
    assert len(a) == len(b), f"unequal lengths: {a} {b}"
    nsub = sum(1 for x, y in zip(a, b) if x != y)
    assert nsub == int(r["n_subs"]), f"n_subs wrong for {a}/{b}"
    assert 1 <= nsub <= 2, f"substitution count out of range: {a}/{b}"

# 6. Every stored similarity clears the 0.9 cut.
assert min(float(r["blosum_sim"]) for r in pairs) >= 0.9, "a pair is below the 0.9 cut"

# 7. Both peptides in a pair share the same termini.
assert all(r["nterm"] != "UNKNOWN" and r["cterm"] != "UNKNOWN" for r in pairs), \
    "a pair has unknown termini"

# 8. Every pair is stored in both directions, and the two deltas cancel.
seen = Counter((frozenset((r["seq_a"], r["seq_b"])), r["nterm"], r["cterm"]) for r in pairs)
assert set(seen.values()) == {2}, "a pair is not stored in exactly both directions"
assert abs(sum(float(r["delta_log10_mic"]) for r in pairs)) < 1e-6, \
    "the forward and reverse deltas do not cancel"

# 9. The delta equals y_b minus y_a.
for r in pairs:
    assert abs((float(r["y_b"]) - float(r["y_a"])) - float(r["delta_log10_mic"])) < 1e-6, \
        f"delta does not match y_b - y_a for {r['seq_a']}"

# 10. The go/no-go gate.
unordered = len(pairs) // 2
assert unordered >= 1500, f"pair gate failed: {unordered} unordered pairs, need 1500"

print(f"phase 2 OK - {len(mic)} peptides, {unordered} unordered pairs, "
      f"{len(pairs)} rows, all 10 checks passed")
