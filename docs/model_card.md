# Model Card

## What these models are

Two models, both built on the same pretrained protein language model.

**The delta-model** (`src/model_delta.py`) reads two close-analog peptides and
predicts the change in log10 MIC against E. coli between them. Both peptides go
through one shared encoder. Their pooled vectors are joined as
`[h_a, h_b, h_a - h_b]` and passed to a two-layer head.

**The absolute baseline** (`src/model_abs.py`) reads one peptide and predicts
its own log10 MIC. A pair's change is worked out at evaluation as
`pred(b) - pred(a)`. It exists to test whether training on the difference is
better than predicting two values and subtracting them.

## Architecture

| | Delta-model | Absolute baseline |
| --- | --- | --- |
| Encoder | ESM-2 `esm2_t12_35M_UR50D` | the same |
| Encoder layers | 12 | 12 |
| Embedding size | 480 | 480 |
| Pooling | masked mean over residues | the same |
| Head input | 1,440 (three joined vectors) | 480 (one vector) |
| Head | Linear 256, ReLU, Dropout 0.1, Linear 1 | the same shape |
| Total parameters | 33,870,547 | 33,624,787 |
| Trainable parameters | 11,454,273 | 11,208,513 |
| Frozen parameters | 22,416,274 | 22,416,274 |

Frozen: the token embedding, encoder layers 0 to 7, and the language-model head.
Trainable: encoder layers 8 to 11 and the task head. Layer freezing was chosen
over LoRA because it needs no extra library.

## Training data

`data/processed/pairs.csv`, built in Phase 2: 2,246 unordered pairs of peptides
that are the same length, carry the same chemical ends, and differ by one or two
amino acids. Each pair is written in both directions, giving 4,492 rows.

Splits are frozen in `splits/split_manifest.json`, built by
`src/make_splits.py` and never regenerated inside the training code.

| | Clustered split | Random split |
| --- | --- | --- |
| How it divides | whole groups of related peptides | pairs at random |
| Train / val / test pairs | 1,572 / 337 / 337 | 1,572 / 337 / 337 |
| Peptides shared, train and test | 0 | 356 |
| Clusters shared, train and test | 0 | 125 |

The clustered split groups peptides at 60% sequence identity, then merges any
two clusters joined by a pair, giving 278 clusters and 193 groups over 1,728
sequences. It was named the headline split in the decision log before any result
was seen. The random split is kept only as the comparison.

## Training settings

| Setting | Value |
| --- | --- |
| Loss | mean squared error on log10 MIC |
| Optimizer | AdamW |
| Learning rate | 1e-4 |
| Batch size | 8 |
| Epochs | 6 |
| Gradient clipping | 1.0 |
| Seed | 42, from `config/seeds.yaml` |
| Hardware | one NVIDIA Tesla T4 on free Google Colab |

Every run is recorded in `logs/experiments.csv` with its config hash, and each
hash has a matching `config/<hash>.yaml`.

## Results so far

Four runs, all checkpointed to Google Drive. These are **validation** numbers.
No model has been scored on a test set yet; that is Phase 4's job.

| Run | Config hash | Best val MSE | Final val MSE | Minutes |
| --- | --- | --- | --- | --- |
| delta, clustered | 1f8c7703 | 0.3558 (epoch 3) | 0.4262 | 3.1 |
| abs, clustered | c4d291b7 | 0.5011 (epoch 5) | 0.5148 | 0.9 |
| delta, random | cd8be65b | 0.1028 (epoch 6) | 0.1028 | 3.4 |
| abs, random | ea2547d7 | 0.1967 (epoch 4) | 0.2084 | 1.3 |

`logs/experiments.csv` records the **final** epoch's loss. The best epoch is what
`best.pt` holds and what Phase 4 will score, so both columns are given here.

### The two models are not directly comparable on these numbers

The delta-model's error is on a **change** in potency between two peptides. The
baseline's error is on a single peptide's **absolute** potency. They are
different targets, so 0.3558 is not "better than" 0.5011. The fair comparison is
Phase 4's: take the baseline's two absolute predictions, subtract them, and score
that against the same pairs the delta-model saw.

### What the delta-model is worth against doing nothing

Because every pair appears in both directions, the deltas are exactly symmetric
about zero, so predicting "no change" for every pair and predicting the mean give
the same error. That is the honest floor to beat.

| Split | MSE of predicting no change | Delta-model best val MSE | Improvement |
| --- | --- | --- | --- |
| Clustered | 0.4731 | 0.3558 | 24.8% |
| Random | 0.3058 | 0.1028 | 66.4% |

Same model, same settings, same amount of training data. The random split makes
the model look about 2.7 times more capable than the clustered split does. That
gap is the leakage this project set out to measure.

### Overfitting

On both clustered runs, validation error bottomed out around epoch 3 to 5 and
then rose while training error kept falling. With 1,572 training pairs and
11.45 million trainable parameters that is expected, and it is why `best.pt`
exists alongside `last.pt`. Six epochs was about right.

### Antisymmetry

Nothing in the architecture forces `f(a,b)` to equal minus `f(b,a)`. The model
has to learn it from seeing every pair written both ways round. Measured on 100
held-out test pairs, the mean absolute value of `f(a,b) + f(b,a)` is **0.0474**,
against a true-label spread of 0.5895 in that set. The rule was learned.

## Intended use

Ranking candidate single and double substitutions of an antimicrobial peptide by
their predicted effect on E. coli potency, to decide which ones are worth making
and testing in a laboratory. It is a screening aid, not a replacement for
measurement.

## Known limitations

- Trained on 1,572 pairs. That is a small dataset for a 33-million-parameter model, and the clustered runs overfit within six epochs.
- All E. coli strains and growth media are pooled, as recorded in the decision log.
- Pairs are limited to one or two substitutions on equal-length peptides. Insertions and deletions are out of scope.
- 3,884 peptides in `mic_clean.csv` carry no terminus information and take no part in training.
- No measure of how far a new peptide is from the training set, so there is no warning when a prediction is being made far outside what the model has seen.
- Only the 35M-parameter encoder was used. The 150M version needs about four times the memory and run time and was out of scope this week.
- No uncertainty estimate of any kind.
- Phase 3 has not scored these models on a held-out test set at all. Every number above is a training or validation number. Phase 4 does the scoring.
