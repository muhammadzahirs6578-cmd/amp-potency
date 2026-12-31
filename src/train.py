"""Train the Δ-model or the absolute-MIC baseline, with a checkpoint every epoch.

Run from the repository root. Examples:
  python src/train.py --model delta --split clustered --overfit 16 --epochs 60
  python src/train.py --model delta --split clustered --epochs 6 --ckpt-dir models/delta_35M
"""
import argparse
import csv
import hashlib
import json
import os
import sys
import time

import torch
import yaml
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data import (PairDataset, PeptideDataset, make_pair_collate,
                  make_peptide_collate)
from model_abs import AbsModel
from model_delta import DeltaModel
from seeding import set_seed

EXPERIMENTS_PATH = "logs/experiments.csv"
EXPERIMENT_FIELDS = ["run_id", "model", "split", "seed", "config_hash", "epochs",
                     "train_loss", "val_loss", "wall_time_s", "checkpoint_path",
                     "ckpt_mb", "ckpt_sha256_8"]


def config_hash(cfg):
    """A short fingerprint of the settings, so a run can always be identified."""
    text = json.dumps(cfg, sort_keys=True)
    return hashlib.md5(text.encode()).hexdigest()[:8]


def file_fingerprint(path):
    """Size in MB and the first 8 characters of the file's SHA-256."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return round(os.path.getsize(path) / 1e6, 1), h.hexdigest()[:8]


def log_run(row):
    rows = []
    if os.path.exists(EXPERIMENTS_PATH):
        with open(EXPERIMENTS_PATH, newline="", encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f) if r["run_id"] != row["run_id"]]
    rows.append(row)
    os.makedirs(os.path.dirname(EXPERIMENTS_PATH), exist_ok=True)
    with open(EXPERIMENTS_PATH, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=EXPERIMENT_FIELDS)
        w.writeheader()
        w.writerows(rows)


def run_epoch(model, loader, device, is_delta, optimizer=None):
    """One pass over a loader. Pass an optimizer to train, leave it out to score."""
    training = optimizer is not None
    model.train(training)
    loss_fn = torch.nn.MSELoss()
    total, seen = 0.0, 0
    for batch in loader:
        if is_delta:
            toks_a, toks_b, y = (t.to(device) for t in batch)
            with torch.set_grad_enabled(training):
                pred = model(toks_a, toks_b)
                loss = loss_fn(pred, y)
        else:
            toks, y = (t.to(device) for t in batch)
            with torch.set_grad_enabled(training):
                pred = model(toks)
                loss = loss_fn(pred, y)
        if training:
            optimizer.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(
                [p for p in model.parameters() if p.requires_grad], 1.0)
            optimizer.step()
        total += loss.item() * y.size(0)
        seen += y.size(0)
    return total / max(seen, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["delta", "abs"], required=True)
    ap.add_argument("--split", choices=["clustered", "random"], default="clustered")
    ap.add_argument("--epochs", type=int, default=6)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--frozen-layers", type=int, default=8)
    ap.add_argument("--overfit", type=int, default=0,
                    help="train on this many items only, as a wiring test")
    ap.add_argument("--ckpt-dir", default=None)
    ap.add_argument("--resume", default=None)
    args = ap.parse_args()

    seed = set_seed()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"device: {device}")
    if device == "cpu":
        print("WARNING: no GPU found. Training on CPU is far slower. "
              "In Colab, use Runtime -> Change runtime type -> T4 GPU.")

    is_delta = args.model == "delta"
    model = (DeltaModel if is_delta else AbsModel)(n_frozen_layers=args.frozen_layers)
    model.to(device)
    trainable = [p for p in model.parameters() if p.requires_grad]
    print(f"trainable parameters: {sum(p.numel() for p in trainable):,} "
          f"of {sum(p.numel() for p in model.parameters()):,}")

    bc = model.alphabet.get_batch_converter()
    make_set = PairDataset if is_delta else PeptideDataset
    collate = (make_pair_collate if is_delta else make_peptide_collate)(bc)

    train_set = make_set(args.split, "train")
    val_set = make_set(args.split, "val")
    if args.overfit:
        if is_delta:
            train_set.rows = train_set.rows[:args.overfit]
        else:
            train_set.items = train_set.items[:args.overfit]
        val_set = train_set
        print(f"OVERFIT MODE: {len(train_set)} items, no shuffling, scored on itself")
    print(f"train items: {len(train_set)}   val items: {len(val_set)}")

    train_loader = DataLoader(train_set, batch_size=args.batch_size,
                              shuffle=not args.overfit, collate_fn=collate)
    val_loader = DataLoader(val_set, batch_size=args.batch_size,
                            shuffle=False, collate_fn=collate)
    optimizer = torch.optim.AdamW(trainable, lr=args.lr)

    cfg = {"model": args.model, "split": args.split, "epochs": args.epochs,
           "batch_size": args.batch_size, "lr": args.lr,
           "frozen_layers": args.frozen_layers, "overfit": args.overfit,
           "encoder": "esm2_t12_35M_UR50D", "seed": seed}
    chash = config_hash(cfg)
    os.makedirs("config", exist_ok=True)
    with open(f"config/{chash}.yaml", "w", encoding="utf-8") as f:
        yaml.safe_dump(cfg, f, sort_keys=True)
    run_id = f"{args.model}_{args.split}_{chash}"
    print(f"config hash: {chash}  ->  config/{chash}.yaml")

    start_epoch = 0
    if args.resume:
        state = torch.load(args.resume, map_location=device, weights_only=False)
        model.load_state_dict(state["model"])
        optimizer.load_state_dict(state["optimizer"])
        start_epoch = state["epoch"]
        print(f"resumed from {args.resume} at epoch {start_epoch}")

    ckpt_dir = args.ckpt_dir or f"models/{args.model}_35M"
    os.makedirs(ckpt_dir, exist_ok=True)
    started = time.time()
    train_loss = val_loss = float("nan")
    best_val = float("inf")
    for epoch in range(start_epoch, args.epochs):
        train_loss = run_epoch(model, train_loader, device, is_delta, optimizer)
        val_loss = run_epoch(model, val_loader, device, is_delta)
        elapsed = time.time() - started
        done = epoch + 1 - start_epoch
        left = (args.epochs - start_epoch - done) * elapsed / done
        print(f"epoch {epoch + 1:3d}/{args.epochs}  "
              f"train MSE {train_loss:.4f}  val MSE {val_loss:.4f}  "
              f"{elapsed / 60:.1f} min used, about {left / 60:.1f} min left")
        blob = {"model": model.state_dict(), "optimizer": optimizer.state_dict(),
                "epoch": epoch + 1, "config": cfg, "config_hash": chash,
                "train_loss": train_loss, "val_loss": val_loss}
        torch.save(blob, os.path.join(ckpt_dir, "last.pt"))
        if val_loss < best_val:
            best_val = val_loss
            torch.save(blob, os.path.join(ckpt_dir, "best.pt"))
            print("           new best val MSE, saved best.pt")

    wall = round(time.time() - started, 1)
    final = os.path.join(ckpt_dir, "last.pt")
    size_mb, sha8 = file_fingerprint(final)
    print(f"\nfinished in {wall} s ({wall / 60:.1f} min). checkpoint: {final}")
    print(f"checkpoint size {size_mb} MB, sha256 starts {sha8}")
    print(f"best val MSE this run: {best_val:.4f} -> {os.path.join(ckpt_dir, 'best.pt')}")
    if not args.overfit:
        log_run({"run_id": run_id, "model": args.model, "split": args.split,
                 "seed": seed, "config_hash": chash, "epochs": args.epochs,
                 "train_loss": round(train_loss, 6), "val_loss": round(val_loss, 6),
                 "wall_time_s": wall, "checkpoint_path": final,
                 "ckpt_mb": size_mb, "ckpt_sha256_8": sha8})
        print(f"logged run {run_id} to {EXPERIMENTS_PATH}")


if __name__ == "__main__":
    main()
