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

## Status

Phase 1 complete: environment proven, raw data pulled.

Phase 2 complete: 9,737 unique peptides in `data/processed/mic_clean.csv`,
1,575 of them measured more than once, and 2,246 unordered pairs in
`data/processed/pairs.csv`. The 1,500-pair gate passed.

See `docs/decision_log.md` for every decision made, `docs/data_card.md` for
the filters and counts, and `logs/data_attrition.csv` for how many rows
survived each stage.
