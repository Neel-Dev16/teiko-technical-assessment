# Teiko Technical Assessment

## Project Overview

This repository implements a complete clinical trial cell-count analysis workflow for the Teiko technical assessment. It loads a source CSV into a normalized SQLite database, generates reproducible analysis outputs, performs responder versus non-responder statistical comparisons, computes baseline cohort summaries, and presents the results in a Streamlit dashboard.

The implementation is intentionally simple and reviewable:

- `load_data.py` owns database creation and CSV ingestion.
- `analyze.py` owns generated analysis artifacts.
- `dashboard.py` is presentation-only and reads existing outputs plus lightweight SQLite statistics.

## Assessment Requirements Implemented

Implemented requirements include:

- Normalized SQLite schema with primary keys, foreign keys, constraints, and indexes.
- CSV loading pipeline for the complete cell-count dataset.
- Part 2 summary table with `sample`, `total_count`, `population`, `count`, and `percentage`.
- Part 3 melanoma/PBMC/miraclib responder analysis with boxplots and Mann-Whitney U tests.
- Part 4 baseline cohort summaries and average B-cell count query.
- Streamlit dashboard for data overview, response analysis, baseline cohort analysis, and output downloads.

## Repository Structure

```text
.
├── Makefile
├── README.md
├── analyze.py
├── dashboard.py
├── load_data.py
├── requirements.txt
├── data/
│   └── cell-count.csv
├── docs/
│   └── IMPLEMENTATION_PLAN.md
└── outputs/
    ├── part4_results.txt
    ├── responder_vs_nonresponder_boxplot.png
    ├── significance_results.csv
    └── summary_table.csv
```

Generated local runtime files such as `cell-count.db`, SQLite WAL files, Python caches, and Matplotlib caches are ignored by git.

## Database Schema Explanation

The SQLite database is generated at the repository root as `cell-count.db`.

The schema separates stable entities, lookup dimensions, samples, and cell-count measurements:

- `projects`: one row per project code.
- `conditions`: clinical condition names such as melanoma, carcinoma, and healthy.
- `treatments`: treatment names such as miraclib, phauximab, and none.
- `responses`: response labels such as yes and no.
- `sample_types`: sample material types such as PBMC and WB.
- `cell_populations`: immune cell population names.
- `subjects`: subject-level clinical attributes linked to project, condition, treatment, and response.
- `samples`: sample-level metadata linked to subjects and sample types.
- `cell_counts`: long-format fact table with one row per sample and immune cell population.

`cell_counts` uses `(sample_id, cell_population_id)` as its primary key. This ensures a sample has at most one count per population while allowing each sample to have multiple population measurements.

## Why the Schema Scales

The source CSV stores immune cell populations as separate columns. The database normalizes those columns into rows in `cell_counts`. This long-format design scales better because:

- Adding a new immune population only inserts a row into `cell_populations`; it does not require a new database column.
- Multiple projects can be loaded without duplicating clinical labels.
- Subject identifiers are scoped by project, which supports future datasets where different projects reuse local subject IDs.
- Indexes on project, condition, sample type, treatment time, and population support cohort filtering and aggregate queries.
- Foreign keys preserve referential integrity between subjects, samples, and measurements.

## Analysis Workflow

Run the full pipeline with:

```bash
make pipeline
```

The pipeline performs these steps:

1. `load_data.py` creates `cell-count.db`, creates all tables, and loads `data/cell-count.csv`.
2. `analyze.py` creates `outputs/summary_table.csv`.
3. `analyze.py` runs the Part 3 responder analysis and writes:
   - `outputs/responder_vs_nonresponder_boxplot.png`
   - `outputs/significance_results.csv`
4. `analyze.py` runs the Part 4 baseline cohort queries and writes:
   - `outputs/part4_results.txt`

## Statistical Methodology

Part 3 filters to:

- `condition = melanoma`
- `treatment = miraclib`
- `sample_type = PBMC`
- `response IN ('yes', 'no')`

For each immune cell population, the analysis compares responder and non-responder relative frequencies. Relative frequency is calculated as:

```text
count / total_count * 100
```

The comparison uses a two-sided Mann-Whitney U test with `alpha = 0.05`. This non-parametric test is appropriate for comparing two independent groups without assuming normally distributed relative frequencies.

The statistical output is saved to `outputs/significance_results.csv` with:

- `population`
- `responder_n`
- `non_responder_n`
- `p_value`
- `significant`

## Dashboard Overview

Start the dashboard with:

```bash
make dashboard
```

The dashboard includes:

- **Data Overview**
  - KPI metrics for projects, subjects, samples, cell-count rows, and populations.
  - Searchable summary table by sample ID.
- **Response Analysis**
  - Cohort size metrics.
  - Dynamic key findings from `significance_results.csv`.
  - Existing generated boxplot for all populations.
  - Population-specific dashboard-only boxplots using existing analysis outputs.
  - Significance table and p-value ranking table.
- **Baseline Cohort Analysis**
  - Project counts, response counts, sex counts, and average B-cell count.
  - Project sample-count bar chart.
- **Downloads**
  - Download buttons for generated output files.

The dashboard does not modify data, rerun statistics, or change analysis logic. It only reads generated outputs and the SQLite database.

## Setup Instructions

Install dependencies with:

```bash
make setup
```

This installs the packages listed in `requirements.txt`.

## Running the Pipeline

To rebuild the database and all required outputs:

```bash
make pipeline
```

Expected generated artifacts:

- `cell-count.db`
- `outputs/summary_table.csv`
- `outputs/responder_vs_nonresponder_boxplot.png`
- `outputs/significance_results.csv`
- `outputs/part4_results.txt`

## Running the Dashboard

Start Streamlit with:

```bash
make dashboard
```

Then open the local URL printed by Streamlit, usually:

```text
http://localhost:8501
```
