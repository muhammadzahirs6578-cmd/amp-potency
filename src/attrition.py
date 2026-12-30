"""One shared helper that records how many rows survived each stage."""
import csv
import os
from datetime import date

LOG_PATH = "logs/data_attrition.csv"
FIELDS = ["date", "stage", "source", "rows_in", "rows_out", "rows_dropped", "notes"]


def log(stage, source, rows_in, rows_out, notes=""):
    """Append one row to logs/data_attrition.csv.

    If a row with the same stage and source is already there it is replaced,
    so running a script twice does not create a duplicate line.
    """
    rows = []
    if os.path.exists(LOG_PATH):
        with open(LOG_PATH, newline="", encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f)
                    if not (r["stage"] == stage and r["source"] == source)]
    rows.append({
        "date": date.today().isoformat(),
        "stage": stage,
        "source": source,
        "rows_in": rows_in,
        "rows_out": rows_out,
        "rows_dropped": rows_in - rows_out,
        "notes": notes,
    })
    os.makedirs(os.path.dirname(LOG_PATH), exist_ok=True)
    with open(LOG_PATH, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"logged {stage} / {source}: {rows_in} in, {rows_out} out")