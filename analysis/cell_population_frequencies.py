"""
analysis/cell_population_frequencies.py — Frequency summary table.

For each sample, computes the total cell count and the relative frequency
(percentage) of each immune cell population.

Output: outputs/frequency_summary.csv
"""

import sqlite3
import pandas as pd
from pathlib import Path

ROOT     = Path(__file__).parent.parent
DB_PATH  = ROOT / "clinical_trial.db"
OUT_DIR  = ROOT / "outputs"


def compute_frequency_summary(connection: sqlite3.Connection) -> pd.DataFrame:
    query = """
        SELECT
            cc.sample_id                                         AS sample,
            SUM(cc.count) OVER (PARTITION BY cc.sample_id)      AS total_count,
            cc.population_name                                   AS population,
            cc.count                                             AS count,
            ROUND(
                100.0 * cc.count /
                SUM(cc.count) OVER (PARTITION BY cc.sample_id),
            2)                                                   AS percentage
        FROM cell_counts cc
        ORDER BY cc.sample_id, cc.population_name
    """
    return pd.read_sql_query(query, connection)


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)

    with sqlite3.connect(DB_PATH) as connection:
        frequency_summary = compute_frequency_summary(connection)

    output_path = OUT_DIR / "frequency_summary.csv"
    frequency_summary.to_csv(output_path, index=False)

    print(f"Frequency summary written: {len(frequency_summary)} rows → {output_path.name}")


if __name__ == "__main__":
    main()