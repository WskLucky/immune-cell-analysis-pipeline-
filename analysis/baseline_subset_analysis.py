"""
analysis/baseline_subset_analysis.py — Baseline subset analysis.

Identifies all melanoma PBMC samples at baseline (time_from_treatment_start = 0)
from patients treated with miraclib, then reports:
    - Number of samples per project
    - Number of subjects by response (responder / non-responder)
    - Number of subjects by sex (male / female)
    - Average B cell count for male responders at baseline

Output: outputs/baseline_subset_results.txt
"""

import sqlite3
import pandas as pd
from pathlib import Path

ROOT    = Path(__file__).parent.parent
DB_PATH = ROOT / "clinical_trial.db"
OUT_DIR = ROOT / "outputs"


def load_baseline_samples(connection: sqlite3.Connection) -> pd.DataFrame:
    """
    Load all melanoma PBMC samples at baseline (time_from_treatment_start = 0)
    from patients treated with miraclib, including subject-level metadata.
    """
    query = """
        SELECT
            s.sample_id,
            s.subject_id,
            sub.project,
            sub.sex,
            s.response
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        WHERE sub.condition               = 'melanoma'
          AND s.treatment                 = 'miraclib'
          AND s.sample_type               = 'PBMC'
          AND s.time_from_treatment_start = 0
        ORDER BY sub.project, s.subject_id
    """
    return pd.read_sql_query(query, connection)


def compute_samples_per_project(baseline_samples: pd.DataFrame) -> pd.DataFrame:
    return (
        baseline_samples.groupby("project")["sample_id"]
        .count()
        .reset_index()
        .rename(columns={"sample_id": "sample_count"})
    )


def compute_response_breakdown(baseline_samples: pd.DataFrame) -> pd.DataFrame:
    """Count subjects by response, excluding healthy subjects with no response."""
    return (
        baseline_samples[baseline_samples["response"].notna()]
        .groupby("response")["subject_id"]
        .nunique()
        .reset_index()
        .rename(columns={"subject_id": "subject_count"})
    )


def compute_sex_breakdown(baseline_samples: pd.DataFrame) -> pd.DataFrame:
    return (
        baseline_samples.groupby("sex")["subject_id"]
        .nunique()
        .reset_index()
        .rename(columns={"subject_id": "subject_count"})
    )


def compute_avg_bcell_male_responders(connection: sqlite3.Connection) -> float:
    """
    Compute the average B cell count for melanoma male responders at baseline.
    """
    query = """
        SELECT ROUND(AVG(cc.count), 2) AS avg_b_cell_count
        FROM cell_counts cc
        JOIN samples  s   ON cc.sample_id  = s.sample_id
        JOIN subjects sub ON s.subject_id  = sub.subject_id
        WHERE sub.condition               = 'melanoma'
          AND sub.sex                     = 'M'
          AND s.treatment                 = 'miraclib'
          AND s.sample_type               = 'PBMC'
          AND s.time_from_treatment_start = 0
          AND s.response                  = 'yes'
          AND cc.population_name          = 'b_cell'
    """
    result = connection.execute(query).fetchone()
    return result[0]


def format_results(
    baseline_samples: pd.DataFrame,
    samples_per_project: pd.DataFrame,
    response_breakdown: pd.DataFrame,
    sex_breakdown: pd.DataFrame,
    avg_bcell_male_responders: float,
) -> str:
    lines = [
        "=" * 60,
        "Baseline Subset Analysis",
        "Melanoma - Miraclib - PBMC - Time = 0",
        "=" * 60,
        "",
        f"Total samples: {len(baseline_samples)}",
        f"Total subjects: {baseline_samples['subject_id'].nunique()}",
        "",
        "Samples per project ",
    ]
    for _, row in samples_per_project.iterrows():
        lines.append(f"  {row['project']}: {row['sample_count']} samples")

    lines += [
        "",
        "Subjects by response",
    ]
    for _, row in response_breakdown.iterrows():
        label = "Responders" if row["response"] == "yes" else "Non-responders"
        lines.append(f"  {label}: {row['subject_count']}")

    lines += [
        "",
        "Subjects by sex",
    ]
    for _, row in sex_breakdown.iterrows():
        label = "Male" if row["sex"] == "M" else "Female"
        lines.append(f"  {label}: {row['subject_count']}")

    lines += [
        "",
        "Average B cell count (male responders at baseline)",
        f"  {avg_bcell_male_responders:.2f}",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)

    with sqlite3.connect(DB_PATH) as connection:
        baseline_samples           = load_baseline_samples(connection)
        avg_bcell_male_responders  = compute_avg_bcell_male_responders(connection)

    samples_per_project = compute_samples_per_project(baseline_samples)
    response_breakdown  = compute_response_breakdown(baseline_samples)
    sex_breakdown       = compute_sex_breakdown(baseline_samples)

    report = format_results(
        baseline_samples,
        samples_per_project,
        response_breakdown,
        sex_breakdown,
        avg_bcell_male_responders,
    )

    print(report)

    output_path = OUT_DIR / "baseline_subset_results.txt"
    output_path.write_text(report)
    print(f"Results written → {output_path.name}")


if __name__ == "__main__":
    main()