"""Two Phase 2 figures for the board: the funnel, and the potency gaps.

Run from the repository root:  python src/plot_phase2.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")           # draw to a file, not to a window
import matplotlib.pyplot as plt

OUT_PATH = "figures/phase2_overview.png"

LABELS = {
    ("phase2_clean", "dbaasp_ecoli.json"): "DBAASP cleaned",
    ("phase2_clean", "grampa.csv"): "GRAMPA cleaned",
    ("phase2_clean", "eippred_train+val.csv"): "EIPpred cleaned",
    ("phase2_merge", "three cleaned tables"): "merged peptides",
    ("phase2_pairs", "mic_clean.csv"): "pairs built",
}


def main():
    with open("data/processed/pairs.csv", newline="", encoding="utf-8") as f:
        deltas = [float(r["delta_log10_mic"]) for r in csv.DictReader(f)]

    stages, values = [], []
    with open("logs/data_attrition.csv", newline="", encoding="utf-8") as f:
        for rec in csv.DictReader(f):
            label = LABELS.get((rec["stage"], rec["source"]))
            if label:
                stages.append(label)
                values.append(int(rec["rows_out"]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.barh(range(len(stages)), values, color="#4878a8")
    ax1.set_yticks(range(len(stages)))
    ax1.set_yticklabels(stages, fontsize=9)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(values) * 1.18)
    ax1.set_xlabel("rows kept")
    ax1.set_title("Phase 2 funnel: rows surviving each stage")
    for i, value in enumerate(values):
        ax1.text(value, i, f"  {value:,}", va="center", fontsize=9)

    ax2.hist(deltas, bins=61, color="#b05a4a", edgecolor="white", linewidth=0.3)
    ax2.axvline(0, color="black", linewidth=0.8, linestyle="--")
    ax2.set_xlabel("change in log10 MIC between paired peptides")
    ax2.set_ylabel("number of pair rows")
    ax2.set_title(f"Potency gap in {len(deltas):,} pair rows")

    fig.tight_layout()
    os.makedirs("figures", exist_ok=True)
    fig.savefig(OUT_PATH, dpi=150)
    print(f"wrote {OUT_PATH}")
    print(f"  funnel stages plotted: {len(stages)}")
    print(f"  pair rows plotted:     {len(deltas)}")


if __name__ == "__main__":
    main()