"""Ten checks over the frozen splits. Run from the repository root.

Needs no PyTorch and no graphics card. It reads data/processed/pairs.csv and
splits/split_manifest.json and stops at the first thing that is wrong.
"""
import csv
import json

PARTS = ("train", "val", "test")

man = json.load(open("splits/split_manifest.json", encoding="utf-8"))
rows = list(csv.DictReader(open("data/processed/pairs.csv", newline="", encoding="utf-8")))


def key(r):
    a, b = sorted((r["seq_a"], r["seq_b"]))
    return f"{a}|{b}|{r['nterm']}|{r['cterm']}"


key_to_id = man["pair_key_to_id"]
cluster = man["sequence_to_cluster"]
group = man["sequence_to_group"]

# 1. The manifest was built from the pair file that is on disk now.
assert man["pair_rows"] == len(rows), \
    f"manifest says {man['pair_rows']} pair rows, file has {len(rows)}"

# 2. Every pair in the file has an id, and every id belongs to a pair.
file_keys = {key(r) for r in rows}
assert file_keys == set(key_to_id), "pair keys in the manifest do not match the file"
assert len(key_to_id) == len(rows) // 2, \
    f"{len(key_to_id)} pair ids for {len(rows)} rows; expected half"

# 3. Every sequence in the file has a cluster and a group.
seqs = {r["seq_a"] for r in rows} | {r["seq_b"] for r in rows}
assert seqs == set(cluster) == set(group), "a sequence is missing a cluster or group"

# 4. Each split places every pair exactly once.
for name in ("clustered_split", "random_split"):
    split = man[name]
    placed = [i for part in PARTS for i in split[part]]
    assert len(placed) == len(set(placed)), f"{name}: a pair is in two parts"
    assert set(placed) == set(key_to_id.values()), f"{name}: a pair is missing"

# 5. Both written orders of a pair always land in the same part.
for name in ("clustered_split", "random_split"):
    where = {i: part for part in PARTS for i in man[name][part]}
    seen = {}
    for r in rows:
        pid = key_to_id[key(r)]
        seen.setdefault(pid, where[pid])
        assert seen[pid] == where[pid], f"{name}: pair {pid} straddles two parts"

# 6. The clustered split shares no peptide between any two parts.
members = {part: set(man["clustered_split"][part]) for part in PARTS}
pep = {part: set() for part in PARTS}
for r in rows:
    pid = key_to_id[key(r)]
    for part in PARTS:
        if pid in members[part]:
            pep[part] |= {r["seq_a"], r["seq_b"]}
for a, b in (("train", "test"), ("train", "val"), ("val", "test")):
    assert not pep[a] & pep[b], f"clustered split leaks {len(pep[a] & pep[b])} peptides between {a} and {b}"

# 7. The clustered split shares no cluster and no group either.
for table in (cluster, group):
    side = {part: {table[s] for s in pep[part]} for part in PARTS}
    for a, b in (("train", "test"), ("train", "val"), ("val", "test")):
        assert not side[a] & side[b], f"clustered split leaks a cluster or group between {a} and {b}"

# 8. The random split DOES share peptides. If it did not, the two splits would
#    be the same and the comparison would prove nothing.
rmembers = {part: set(man["random_split"][part]) for part in PARTS}
rpep = {part: set() for part in PARTS}
for r in rows:
    pid = key_to_id[key(r)]
    for part in PARTS:
        if pid in rmembers[part]:
            rpep[part] |= {r["seq_a"], r["seq_b"]}
shared = len(rpep["train"] & rpep["test"])
assert shared > 0, "the random split shares no peptides; it is not a random split"

# 9. The parts are the sizes the fractions asked for, within one percent.
for name in ("clustered_split", "random_split"):
    total = len(key_to_id)
    for part, want in (("train", 0.70), ("val", 0.15), ("test", 0.15)):
        got = len(man[name][part]) / total
        assert abs(got - want) < 0.01, f"{name}/{part} is {got:.3f}, wanted {want}"

# 10. The seed in the manifest is the project seed.
import yaml
assert man["seed"] == yaml.safe_load(open("config/seeds.yaml", encoding="utf-8"))["seed"], \
    "the manifest was built with a different seed than config/seeds.yaml holds"

print(f"phase 3 splits OK - {len(key_to_id)} pairs, {len(seqs)} peptides, "
      f"{man['n_clusters']} clusters, {man['n_groups']} groups, "
      f"0 peptides leaked in the clustered split, {shared} shared by the random split, "
      f"all 10 checks passed")
