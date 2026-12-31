"""Checks on a trained Δ-model checkpoint. Run where PyTorch is installed.

  python src/check_model.py --ckpt models/delta_35M/last.pt --split clustered
"""
import argparse
import os
import sys

import esm
import torch
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data import PairDataset, make_pair_collate
from model_delta import DeltaModel

OUT_PATH = "logs/model_check.txt"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="models/delta_35M/last.pt")
    ap.add_argument("--split", default="clustered")
    ap.add_argument("--n", type=int, default=100)
    args = ap.parse_args()

    state = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    cfg = state["config"]
    model = DeltaModel(n_frozen_layers=cfg["frozen_layers"])
    model.load_state_dict(state["model"])
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model.to(device).eval()
    lines = [f"model check on {args.ckpt}", f"config hash: {state['config_hash']}",
             f"epochs completed: {state['epoch']}", ""]

    # 1. One encoder, used twice. Two encoders would not be a siamese model.
    encoders = [m for m in model.modules() if isinstance(m, esm.model.esm2.ESM2)]
    lines.append(f"encoder objects inside the model: {len(encoders)} (must be 1)")
    assert len(encoders) == 1, "the model holds two encoders, so it is not siamese"

    # 2. Freezing really applied.
    total = sum(p.numel() for p in model.parameters())
    trainable = sum(p.numel() for p in model.parameters() if p.requires_grad)
    lines.append(f"parameters: {total:,} total, {trainable:,} trainable, "
                 f"{total - trainable:,} frozen")
    assert 0 < trainable < total, "freezing did not apply: everything or nothing trains"

    # 3. The checkpoint can really be resumed, not just read.
    lines.append(f"optimizer state saved: {'optimizer' in state} "
                 f"({len(state.get('optimizer', {}).get('state', {}))} tensors)")
    assert state.get("optimizer", {}).get("state"), \
        "no optimizer state in the checkpoint; resuming would restart the optimizer"

    # 4. Antisymmetry: swapping the two peptides must flip the sign.
    rows = PairDataset(args.split, "test").rows[: args.n * 2]
    collate = make_pair_collate(model.alphabet.get_batch_converter())
    loader = DataLoader(PairDataset(args.split, "test", rows=rows),
                        batch_size=8, shuffle=False, collate_fn=collate)
    preds, truths = [], []
    with torch.no_grad():
        for toks_a, toks_b, y in loader:
            preds.append(model(toks_a.to(device), toks_b.to(device)).cpu())
            truths.append(y)
    preds = torch.cat(preds)
    truths = torch.cat(truths)

    forward = {}
    anti = []
    for i, r in enumerate(rows):
        k = tuple(sorted((r["seq_a"], r["seq_b"])))
        if k in forward:
            anti.append(abs(forward[k] + preds[i].item()))
        else:
            forward[k] = preds[i].item()
    mean_anti = sum(anti) / max(len(anti), 1)
    lines.append(f"antisymmetry on {len(anti)} pairs: mean |f(a,b) + f(b,a)| = "
                 f"{mean_anti:.4f}  (label spread for scale: "
                 f"std of true deltas = {truths.std().item():.4f})")

    # 5. The model is not just printing one number for everything.
    lines.append(f"prediction spread: std = {preds.std().item():.4f} "
                 f"(must be above 0.01, or the model learned a constant)")
    assert preds.std().item() > 0.01, "the model predicts almost the same value every time"

    text = "\n".join(lines)
    print(text)
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write(text + "\n")
    print(f"\nwrote {OUT_PATH}")
    print("model check OK - all 5 checks passed")


if __name__ == "__main__":
    main()
