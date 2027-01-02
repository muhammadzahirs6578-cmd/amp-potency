# AMP Potency Project

This project predicts how a single amino acid substitution changes the potency of an antimicrobial peptide against *E. coli*, trained directly on the difference in potency between close analogs rather than on absolute MIC values.

## Setup

Phase 1 and Phase 2 need no graphics card. Python 3.9 or newer is enough.

    python -m pip install -r requirements.txt

Phase 3 onward runs in Google Colab on a T4 GPU. See `logs/environment.md`
for the GPU and package versions recorded there.

## Reproducing Phase 2

Run these from the repository root, in order. The whole pipeline takes about
two seconds.

    python src/clean_dbaasp.py
    python src/clean_grampa.py
    python src/clean_eippred.py
    python src/merge_mic.py
    python src/build_pairs.py
    python src/test_phase2.py
    python src/plot_phase2.py

The last two print `phase 2 OK` and write `figures/phase2_overview.png`.
`src/build_pairs.py` exits with code 1 if fewer than 1,500 unordered pairs
are found.

## Reproducing Phase 3

Phase 3 has two halves. The split work runs on any laptop in about fifteen seconds.

    python src/make_splits.py
    python src/check_leakage.py
    python src/test_phase3.py

`src/check_leakage.py` exits with code 1 if the clustered split leaks anything.
`src/test_phase3.py` prints `all 10 checks passed`.

Training needs a graphics card and runs in Google Colab. Open
`notebooks/03_train.ipynb` from GitHub, which carries the T4 accelerator in its
metadata, and run the cells in order. They install the packages listed in
`requirements-colab.txt`, mount Google Drive, clone this branch, and run:

    python src/train.py --model delta --split clustered --epochs 6 --batch-size 8 --lr 1e-4 --ckpt-dir <drive folder>
    python src/train.py --model abs   --split clustered --epochs 6 --batch-size 8 --lr 1e-4 --ckpt-dir <drive folder>
    python src/train.py --model delta --split random    --epochs 6 --batch-size 8 --lr 1e-4 --ckpt-dir <drive folder>
    python src/train.py --model abs   --split random    --epochs 6 --batch-size 8 --lr 1e-4 --ckpt-dir <drive folder>
    python src/check_model.py --ckpt <drive folder>/best.pt --split clustered

Each run takes one to four minutes on a free T4.

## Where the model checkpoints are

They are **not** in this repository. Each one is about 225 MB and `.gitignore`
blocks `*.pt` on purpose. They live in Google Drive under `MyDrive/amp/models/`,
in four folders named after their run. `logs/experiments.csv` records every run
with its config hash, file size and SHA-256 fingerprint, and each config hash
has a matching `config/<hash>.yaml`. To rebuild a model from scratch, run the
command above with its settings.

## Status

Phase 1 complete: environment proven, raw data pulled.

Phase 2 complete: 9,737 unique peptides in `data/processed/mic_clean.csv`,
1,575 of them measured more than once, and 2,246 unordered pairs in
`data/processed/pairs.csv`. The 1,500-pair gate passed.

Phase 3 complete: both splits frozen in `splits/split_manifest.json` with zero
peptide, cluster or group leakage in the clustered split against 356 peptides
shared by the random split, and four trained models, two architectures under two
splits, all checkpointed to Google Drive. Against a predict-no-change floor the
delta-model cut validation error by 24.8% on the clustered split and 66.4% on
the random split.

Nothing has been scored on a test set yet. Every number above is a training or
validation number; Phase 4 does the scoring.

See `docs/decision_log.md` for every decision made, `docs/data_card.md` for the
filters and counts, `docs/model_card.md` for the architecture and its limits,
`logs/data_attrition.csv` for how many rows survived each stage,
`logs/leakage_check.txt` for the proof that the splits are clean, and
`logs/model_check.txt` for the checks on the trained model.
