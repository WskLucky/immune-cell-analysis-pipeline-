# Immune Cell Analysis Pipeline 

This project builds a full data pipeline to analyze immune cell population dynamics in a clinical trial dataset. It includes a relational SQLite database, statistical analysis of treatment response, and an interactive dashboard for visualizing immune cell frequencies across patient groups.

---

## Prerequisites

- **Python 3.8 or higher**
- **pip** package manager
- **Make** (optional, for Makefile commands)

---

## Setup & Installation

### 1. Clone the repository
```bash
git clone https://github.com/WskLucky/immune-cell-analysis-pipeline.git
cd immune-cell-analysis-pipeline
```

### 2. Install dependencies
```bash
make setup
```

Or manually install with pip:
```bash
pip install -r requirements.txt
```

The project requires:
- **pandas** — data manipulation and CSV parsing
- **scipy** — statistical analysis
- **matplotlib** & **seaborn** — visualization
- **dash** & **plotly** — interactive dashboard

---

## Running on GitHub Codespaces

This project is fully compatible with GitHub Codespaces. To run the complete pipeline:

1. **Create a Codespace** from the GitHub repository
2. **Install dependencies:**
   ```bash
   make setup
   ```
3. **Run the entire pipeline:**
   ```bash
   make pipeline
   ```
   This will initialize the database, load data, and generate all analysis outputs to `outputs/`.
4. **Launch the dashboard:**
   ```bash
   make dashboard
   ```
   The dashboard will be accessible via a forwarded URL provided by Codespaces (typically `http://127.0.0.1:8050`).

---

## Running the Pipeline Locally

### Full pipeline (data loading + analysis)
```bash
make pipeline
```

This runs in sequence:
1. `python load_data.py` — Creates SQLite database from CSV data
2. `python analysis/cell_population_frequencies.py` — Computes cell frequencies
3. `python analysis/responder_analysis.py` — Analyzes treatment response
4. `python analysis/baseline_subset_analysis.py` — Computes baseline subsets

Output files are saved to `outputs/`.

### Individual steps

Load and initialize the database:
```bash
python load_data.py
```

Run a specific analysis:
```bash
python analysis/cell_population_frequencies.py
python analysis/responder_analysis.py
python analysis/baseline_subset_analysis.py
```

### Launch dashboard
```bash
make dashboard
```

Open your browser to `http://127.0.0.1:8050/` to explore:
- **Frequency Summary** — Filterable table of cell population frequencies
- **Responder Analysis** — Boxplots and statistical test results
- **Baseline Subset** — Baseline query results

---

## Database Schema

The SQLite database (`clinical_trial.db`) uses three tables:

### `subjects`
One row per patient. Stores stable patient-level attributes.

| Column | Type | Description |
|---|---|---|
| `subject_id` | TEXT (PK) | Unique patient identifier |
| `project` | TEXT | Project/cohort identifier |
| `condition` | TEXT | Disease indication (e.g. melanoma) |
| `age` | INTEGER | Patient age |
| `sex` | TEXT | Patient sex |

### `samples`
One row per biological sample. A subject can have many samples (e.g. at different timepoints).

| Column | Type | Description |
|---|---|---|
| `sample_id` | TEXT (PK) | Unique sample identifier |
| `subject_id` | TEXT (FK) | Links to subject |
| `sample_type` | TEXT | e.g. PBMC |
| `treatment` | TEXT | Drug administered |
| `response` | TEXT | `yes` / `no` / NULL |
| `time_from_treatment_start` | INTEGER | Days from treatment start |

### `cell_counts`
Fact table — one row per sample × population pair.

| Column | Type | Description |
|---|---|---|
| `count_id` | INTEGER (PK) | Auto-increment surrogate key |
| `sample_id` | TEXT (FK) | Links to sample |
| `population_name` | TEXT | e.g. `b_cell`, `cd8_t_cell` |
| `count` | INTEGER | Raw cell count |

---

### Schema Rationale & Scalability

**Why separate `subjects` from `samples`?**
A patient is a distinct entity from a sample. The raw CSV repeats patient demographics (age, sex, condition) on every sample row, once per timepoint. Separating them into their own table eliminates that redundancy and makes patient-level queries (e.g. how many male subjects per project) straightforward without aggregation tricks.

**Why store `population_name` as text directly on `cell_counts`?**
An earlier version of the schema used a separate `cell_populations` lookup table, storing an integer `population_id` in `cell_counts` instead of the name string. This is a common normalization pattern and has real benefits at scale: it eliminates string repetition across millions of rows, enforces valid population names via foreign key, and allows metadata (display names, categories like `lymphocyte` vs `myeloid`) to be attached to each population without touching the fact table.

However, for this project those benefits don't materialize. With 52,500 rows and only five fixed population names, the storage difference is negligible and SQLite handles the scale trivially. The lookup table also adds a join to every query without returning anything a text column can't provide on its own. The simpler design, storing `population_name` directly, is easier to read and easier to query. The lookup table would be worth adding back if population metadata or millions of rows were ever in scope.


**Why convert cell counts from wide format to long format?**
The raw CSV stores cell populations as separate columns, one column per population per sample row:

```
sample_id,   b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte
sample00000,  10908,      24440,      20491,   13864,    23511
```

The database stores them in long format instead, one row per sample x population pair:

```
sample_id,   population_name,  count
sample00000,          b_cell,  10908
sample00000,      cd8_t_cell,  24440
...
```

Wide format is convenient for humans reading a spreadsheet, but it encodes structure in column names rather than data. This creates several problems. Adding a new cell population requires an `ALTER TABLE` to add a column. Aggregating across populations requires listing every column by name. Filtering to a specific population means a `WHERE` clause can't be used, you'd have to select a specific column instead. In long format, all of these become simple, uniform SQL: `WHERE population_name = 'b_cell'`, `GROUP BY population_name`, and new populations are just new rows. The long format also maps naturally to how analytical queries are written and how plotting libraries expect data to be shaped.

**How this scales to hundreds of projects and thousands of samples:**

| Challenge | How the schema handles it |
|---|---|
| New cell populations | Insert rows into `cell_counts` with the new name — no schema change |
| New projects | `project` column on `subjects` partitions naturally |
| Patient-level analytics | `subjects` table isolates demographics from sample data |
| Fast filtering | Indexes on `sample_id`, `subject_id`, `project`, `population_name` |

## Code Structure
 
### `load_data.py`
Initializes the SQLite database and ingests `data/cell-count.csv`. Run directly with `python load_data.py`. Drops and recreates the database on each run so the pipeline is fully reproducible.
 
### `analysis/cell_population_frequencies.py`
Queries the database to compute the relative frequency of each cell population per sample. Uses a SQL window function (`SUM(count) OVER (PARTITION BY sample_id)`) to compute per-sample totals while preserving row-level granularity, allowing percentage calculations without requiring a separate aggregation and join step. Compared to a GROUP BY or CTE-based approach, the window function expresses the aggregation inline with the original dataset, avoiding the need for a separate re-join to restore row-level detail. Writes results to `outputs/frequency_summary.csv`.
 
Output columns: `sample`, `total_count`, `population`, `count`, `percentage`.

### `analysis/responder_analysis.py`
Reads the frequency summary CSV produced by `cell_population_frequencies.py` and joins it with sample metadata from the database to filter down to melanoma patients treated with miraclib (PBMC samples only). The percentages come from the summary table; the database is only consulted for the metadata columns needed to filter (condition, treatment, sample_type, response). Compares the relative frequency of each immune cell population between responders and non-responders using the Mann-Whitney U test rather than a t-test, because it makes no assumption about normality, which is appropriate for percentage data where the distribution shape is unknown. Produces a boxplot grid and a CSV of per-population test results.
 
Outputs: `outputs/responder_boxplots.png`, `outputs/statistical_results.csv`.

### `analysis/baseline_subset_analysis.py`
Identifies all melanoma PBMC samples at baseline (time_from_treatment_start = 0) from patients treated with miraclib. Reports the number of samples per project, subjects by response, subjects by sex, and the average B cell count for male responders at baseline. Writes a formatted summary to `outputs/baseline_subset_results.txt`.

### `dashboard/app.py`
A Dash application with three tabs, one per analysis part. Reads exclusively from pre-computed pipeline outputs (it does not requery the database or recompute anything). Dash was chosen over Streamlit because it offers explicit layout control, proper multi-tab structure, and a clean server model that fits naturally with `make dashboard`.
 
- **Frequency Summary** — filterable, sortable table of all cell population frequencies, with dropdowns for condition, treatment, and population
- **Responder Analysis** — the boxplot image, summary stat badges, and the full statistical results table with significance highlighted
- **Baseline Subset** — key numbers as stat badges and the average B cell count for male responders at baseline
 
Run with `make dashboard`

Then open the URL provided by your environment:
- Local: http://127.0.0.1:8050/
- Codespaces: use the forwarded port URL