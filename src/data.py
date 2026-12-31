"""Datasets that read split membership from splits/split_manifest.json only.

The manifest is the single source of truth. Nothing here can place a pair into
a split by itself, so no code path can quietly leak test data into training.
"""
import csv
import json

import torch
from torch.utils.data import Dataset

PAIRS_PATH = "data/processed/pairs.csv"
MANIFEST_PATH = "splits/split_manifest.json"


def pair_key(row):
    """One stable name for a pair, the same whichever order it is written in."""
    a, b = sorted((row["seq_a"], row["seq_b"]))
    return f"{a}|{b}|{row['nterm']}|{row['cterm']}"


def load_manifest(path=MANIFEST_PATH):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def load_rows(split, part, pairs_path=PAIRS_PATH, manifest=None):
    """Return the pairs.csv rows belonging to one part of one split.

    split is "clustered" or "random". part is "train", "val" or "test".
    """
    man = manifest or load_manifest()
    wanted = set(man[f"{split}_split"][part])
    key_to_id = man["pair_key_to_id"]
    with open(pairs_path, newline="", encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if key_to_id[pair_key(r)] in wanted]


class PairDataset(Dataset):
    """One item is (sequence A, sequence B, the change in log10 MIC)."""

    def __init__(self, split, part, rows=None, **kwargs):
        self.rows = rows if rows is not None else load_rows(split, part, **kwargs)
        self.split, self.part = split, part

    def __len__(self):
        return len(self.rows)

    def __getitem__(self, i):
        r = self.rows[i]
        return r["seq_a"], r["seq_b"], float(r["delta_log10_mic"])


class PeptideDataset(Dataset):
    """One item is (sequence, its own log10 MIC).

    Built from the same rows the Δ-model sees, so the absolute baseline is
    trained on exactly the same peptides and labels, never more.
    """

    def __init__(self, split, part, rows=None, **kwargs):
        rows = rows if rows is not None else load_rows(split, part, **kwargs)
        seen = {}
        for r in rows:
            seen.setdefault(r["seq_a"], float(r["y_a"]))
            seen.setdefault(r["seq_b"], float(r["y_b"]))
        self.items = sorted(seen.items())
        self.split, self.part = split, part

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        seq, y = self.items[i]
        return seq, y


def make_pair_collate(batch_converter):
    """Turn a list of (seq_a, seq_b, y) into padded token tensors."""
    def collate(batch):
        a = [("a", s) for s, _, _ in batch]
        b = [("b", s) for _, s, _ in batch]
        _, _, toks_a = batch_converter(a)
        _, _, toks_b = batch_converter(b)
        y = torch.tensor([v for _, _, v in batch], dtype=torch.float32)
        return toks_a, toks_b, y
    return collate


def make_peptide_collate(batch_converter):
    """Turn a list of (sequence, y) into padded token tensors."""
    def collate(batch):
        _, _, toks = batch_converter([("p", s) for s, _ in batch])
        y = torch.tensor([v for _, v in batch], dtype=torch.float32)
        return toks, y
    return collate
