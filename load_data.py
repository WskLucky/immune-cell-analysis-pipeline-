"""
load_data.py — Database initialization and CSV ingestion.

Usage:
    python load_data.py

Creates clinical_trial.db in the repository root and loads all rows
from data/cell-count.csv into a normalized SQLite schema.
"""

import sqlite3
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).parent
DB_PATH = ROOT / "clinical_trial.db"
CSV_PATH = ROOT / "data" / "cell-count.csv"

POPULATION_COLUMNS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS subjects (
    subject_id  TEXT PRIMARY KEY,
    project     TEXT NOT NULL,
    condition   TEXT,
    age         INTEGER,
    sex         TEXT
);

CREATE TABLE IF NOT EXISTS samples (
    sample_id                   TEXT PRIMARY KEY,
    subject_id                  TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type                 TEXT,
    treatment                   TEXT,
    response                    TEXT,
    time_from_treatment_start   INTEGER
);

CREATE TABLE IF NOT EXISTS cell_counts (
    count_id        INTEGER PRIMARY KEY AUTOINCREMENT,
    sample_id       TEXT    NOT NULL REFERENCES samples(sample_id),
    population_name TEXT    NOT NULL,
    count           INTEGER NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_cell_counts_sample
    ON cell_counts(sample_id);

CREATE INDEX IF NOT EXISTS idx_cell_counts_population
    ON cell_counts(population_name);

CREATE INDEX IF NOT EXISTS idx_samples_subject
    ON samples(subject_id);

CREATE INDEX IF NOT EXISTS idx_subjects_project
    ON subjects(project);
"""


def init_db(connection: sqlite3.Connection) -> None:
    connection.executescript(SCHEMA_SQL)
    connection.commit()
    print("Schema initialized.")


def load_csv(connection: sqlite3.Connection) -> None:
    data = pd.read_csv(CSV_PATH)
    print(f"CSV read: {len(data)} rows.")

    subjects_data = (
        data[["subject", "project", "condition", "age", "sex"]]
        .drop_duplicates(subset=["subject"])
        .rename(columns={"subject": "subject_id"})
    )
    subjects_data.to_sql("subjects", connection, if_exists="append", index=False)
    print(f"Subjects inserted: {len(subjects_data)}")

    samples_data = (
        data[["sample", "subject", "sample_type", "treatment",
               "response", "time_from_treatment_start"]]
        .rename(columns={"sample": "sample_id", "subject": "subject_id"})
    )
    samples_data = samples_data.where(pd.notna(samples_data), None)
    samples_data.to_sql("samples", connection, if_exists="append", index=False)
    print(f"Samples inserted: {len(samples_data)}")

    count_rows = []
    for _, row in data.iterrows():
        for pop_name in POPULATION_COLUMNS:
            count_rows.append((row["sample"], pop_name, int(row[pop_name])))

    connection.executemany(
        "INSERT INTO cell_counts (sample_id, population_name, count) VALUES (?, ?, ?)",
        count_rows,
    )
    connection.commit()
    print(f"Cell count rows inserted: {len(count_rows)}")


def main() -> None:
    if not CSV_PATH.exists():
        raise FileNotFoundError(
            f"Input file not found: {CSV_PATH}\n"
            "Please place cell-count.csv in the data/ directory."
        )

    # Remove stale DB so each run is clean and fully reproducible
    if DB_PATH.exists():
        DB_PATH.unlink()
        print("Removed existing database.")

    with sqlite3.connect(DB_PATH) as connection:
        init_db(connection)
        load_csv(connection)

    print(f"\nDatabase ready: {DB_PATH.name}")


if __name__ == "__main__":
    main()