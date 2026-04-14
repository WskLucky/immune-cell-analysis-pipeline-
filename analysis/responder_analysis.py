"""
analysis/responder_analysis.py — Statistical analysis of responders vs non-responders.

Reads the frequency summary table produced by cell_population_frequencies.py
and joins it with sample metadata from the database to filter down to melanoma
patients treated with miraclib (PBMC samples only). Compares the relative
frequency of each immune cell population between responders and non-responders
using the Mann-Whitney U test.

Outputs:
    outputs/responder_boxplots.png  — boxplots of population frequencies
    outputs/statistical_results.csv — per-population test results
"""

import sqlite3
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path

ROOT             = Path(__file__).parent.parent
DB_PATH          = ROOT / "clinical_trial.db"
OUT_DIR          = ROOT / "outputs"
SUMMARY_CSV_PATH = OUT_DIR / "frequency_summary.csv"

POPULATION_DISPLAY_NAMES = {
    "b_cell":     "B Cell",
    "cd4_t_cell": "CD4 T Cell",
    "cd8_t_cell": "CD8 T Cell",
    "nk_cell":    "NK Cell",
    "monocyte":   "Monocyte",
}

# Standard significance threshold for p-values in biomedical research
SIGNIFICANCE_THRESHOLD = 0.05


def load_sample_metadata(connection: sqlite3.Connection) -> pd.DataFrame:
    """
    Load the metadata needed to filter samples: condition, treatment,
    sample_type, and response. These fields are not in the frequency summary
    CSV, so we fetch them from the database to join against it.
    """
    query = """
        SELECT
            s.sample_id,
            sub.condition,
            s.treatment,
            s.sample_type,
            s.response
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
    """
    return pd.read_sql_query(query, connection)


def filter_melanoma_miraclib_pbmc(
    frequency_summary: pd.DataFrame,
    sample_metadata: pd.DataFrame,
) -> pd.DataFrame:
    """
    Filter the frequency summary to melanoma + miraclib + PBMC samples with
    a recorded response. The percentages come from the summary table produced
    by cell_population_frequencies.py; metadata for filtering is joined from the database.
    """
    filtered_metadata = sample_metadata[
        (sample_metadata["condition"]   == "melanoma") &
        (sample_metadata["treatment"]   == "miraclib") &
        (sample_metadata["sample_type"] == "PBMC") &
        (sample_metadata["response"].notna())
    ][["sample_id", "response"]]

    return frequency_summary.merge(
        filtered_metadata,
        left_on="sample",
        right_on="sample_id",
    ).drop(columns="sample_id")


def run_mannwhitney_per_population(frequency_data: pd.DataFrame) -> pd.DataFrame:
    """
    Run a Mann-Whitney U test for each cell population comparing responders
    vs non-responders.

    Mann-Whitney U is used instead of a t-test because it makes no assumption
    about normality, which is appropriate for percentage data where the distribution
    shape is unknown.
    """
    results = []
    for population_name in frequency_data["population"].unique():
        population_data      = frequency_data[frequency_data["population"] == population_name]
        responder_values     = population_data[population_data["response"] == "yes"]["percentage"]
        non_responder_values = population_data[population_data["response"] == "no"]["percentage"]

        u_statistic, p_value = stats.mannwhitneyu(
            responder_values,
            non_responder_values,
            alternative="two-sided",
        )
        results.append({
            "population":             population_name,
            "responder_mean_pct":     round(responder_values.mean(), 2),
            "non_responder_mean_pct": round(non_responder_values.mean(), 2),
            "u_statistic":            round(u_statistic, 2),
            "p_value":                round(p_value, 4),
            "significant":            p_value < SIGNIFICANCE_THRESHOLD,
        })

    return pd.DataFrame(results).sort_values("p_value")


def plot_responder_boxplots(frequency_data: pd.DataFrame, output_path: Path) -> None:
    """
    Produce a boxplot grid comparing the distribution of relative 
    frequencies between responders and non-responders.
    """
    plot_data = frequency_data.copy()
    plot_data["population_label"] = plot_data["population"].map(POPULATION_DISPLAY_NAMES)
    plot_data["Response"] = plot_data["response"].map(
        {"yes": "Responder", "no": "Non-Responder"}
    )

    population_labels = list(POPULATION_DISPLAY_NAMES.values())
    figure, axes = plt.subplots(1, len(population_labels), figsize=(16, 6), sharey=False)
    figure.suptitle(
        "Cell Population Frequencies: Responders vs Non-Responders\n"
        "(Melanoma · Miraclib · PBMC)",
        fontsize=13,
        fontweight="bold",
        y=1.01,
    )

    palette = {"Responder": "#4C9BE8", "Non-Responder": "#E87C4C"}

    for axis, population_label in zip(axes, population_labels):
        panel_data = plot_data[plot_data["population_label"] == population_label]
        sns.boxplot(
            data=panel_data,
            x="Response",
            y="percentage",
            hue="Response",
            palette=palette,
            width=0.5,
            linewidth=1.2,
            flierprops={"marker": "o", "markersize": 3, "alpha": 0.5},
            ax=axis,
            legend=False,
        )
        axis.set_title(population_label, fontsize=11, fontweight="bold")
        axis.set_xlabel("")
        axis.set_ylabel("Frequency (%)" if axis == axes[0] else "")
        axis.tick_params(axis="x", labelsize=9)

    plt.tight_layout()
    figure.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    print(f"Boxplots saved → {output_path.name}")


def main() -> None:
    if not SUMMARY_CSV_PATH.exists():
        raise FileNotFoundError(
            f"Frequency summary not found: {SUMMARY_CSV_PATH}\n"
            "Run analysis/cell_population_frequencies.py first."
        )
 
    frequency_summary = pd.read_csv(SUMMARY_CSV_PATH)
 
    with sqlite3.connect(DB_PATH) as connection:
        sample_metadata = load_sample_metadata(connection)
 
    filtered_data = filter_melanoma_miraclib_pbmc(frequency_summary, sample_metadata)
 
    sample_counts = (
        filtered_data.drop_duplicates(subset="sample")
        ["response"].value_counts()
    )
    print(f"Filtered to {filtered_data['sample'].nunique()} samples "
          f"(melanoma · miraclib · PBMC) — "
          f"responders: {sample_counts.get('yes', 0)}, "
          f"non-responders: {sample_counts.get('no', 0)}")
 
    statistical_results = run_mannwhitney_per_population(filtered_data)
 
    statistical_results_path = OUT_DIR / "statistical_results.csv"
    statistical_results.to_csv(statistical_results_path, index=False)
    print(f"Statistical results saved → {statistical_results_path.name}")
    print(statistical_results.to_string(index=False))
 
    significant_populations = statistical_results[statistical_results["significant"]]
    if len(significant_populations):
        print(f"\nSignificant populations (p < {SIGNIFICANCE_THRESHOLD}):")
        for _, row in significant_populations.iterrows():
            print(f"  {row['population']:15}  p={row['p_value']:.4f}  "
                  f"responders={row['responder_mean_pct']}%  "
                  f"non-responders={row['non_responder_mean_pct']}%")
    else:
        print(f"\n  No populations reached significance at p < {SIGNIFICANCE_THRESHOLD}")
 
    plot_responder_boxplots(filtered_data, OUT_DIR / "responder_boxplots.png")


if __name__ == "__main__":
    main()