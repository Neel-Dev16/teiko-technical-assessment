#!/usr/bin/env python3
"""Generate assessment analysis artifacts.

Part 2 creates a per-sample/per-population summary table.
Part 3 compares melanoma PBMC samples treated with miraclib across responder
groups. Part 4 creates baseline cohort counts for future dashboard use.
"""

from __future__ import annotations

import argparse
import csv
import os
import sqlite3
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parent / ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu


REPO_ROOT = Path(__file__).resolve().parent
DEFAULT_DATABASE_PATH = REPO_ROOT / "cell-count.db"
DEFAULT_SUMMARY_PATH = REPO_ROOT / "outputs" / "summary_table.csv"
DEFAULT_BOXPLOT_PATH = REPO_ROOT / "outputs" / "responder_vs_nonresponder_boxplot.png"
DEFAULT_SIGNIFICANCE_PATH = REPO_ROOT / "outputs" / "significance_results.csv"
DEFAULT_PART4_PATH = REPO_ROOT / "outputs" / "part4_results.txt"
SUMMARY_COLUMNS = ["sample", "total_count", "population", "count", "percentage"]
SIGNIFICANCE_COLUMNS = [
    "population",
    "responder_n",
    "non_responder_n",
    "p_value",
    "significant",
]
ALPHA = 0.05


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate assessment analysis outputs from the SQLite database."
    )
    parser.add_argument(
        "--database",
        type=Path,
        default=DEFAULT_DATABASE_PATH,
        help="SQLite database to read. Defaults to ./cell-count.db.",
    )
    parser.add_argument(
        "--summary-output",
        type=Path,
        default=DEFAULT_SUMMARY_PATH,
        help="Part 2 CSV file to write. Defaults to ./outputs/summary_table.csv.",
    )
    parser.add_argument(
        "--boxplot-output",
        type=Path,
        default=DEFAULT_BOXPLOT_PATH,
        help="Part 3 boxplot PNG to write.",
    )
    parser.add_argument(
        "--significance-output",
        type=Path,
        default=DEFAULT_SIGNIFICANCE_PATH,
        help="Part 3 significance CSV to write.",
    )
    parser.add_argument(
        "--part4-output",
        type=Path,
        default=DEFAULT_PART4_PATH,
        help="Part 4 text report to write.",
    )
    return parser.parse_args()


def connect_read_only(database_path: Path) -> sqlite3.Connection:
    """Open the database read-only so analysis cannot mutate source data."""
    if not database_path.exists():
        raise FileNotFoundError(f"Database file not found: {database_path}")

    uri = f"file:{database_path.resolve()}?mode=ro"
    connection = sqlite3.connect(uri, uri=True)
    connection.row_factory = sqlite3.Row
    return connection


def summary_query() -> str:
    """Return the deterministic Part 2 summary query.

    The totals CTE computes one denominator per sample from all populations in
    cell_counts. Joining it back to each population row produces exactly one
    output row per sample/population combination.
    """
    return """
        WITH totals AS (
            SELECT
                sample_id,
                SUM(count) AS total_count
            FROM cell_counts
            GROUP BY sample_id
        )
        SELECT
            samples.sample_code AS sample,
            totals.total_count AS total_count,
            cell_populations.population_name AS population,
            cell_counts.count AS count,
            (CAST(cell_counts.count AS REAL) / totals.total_count) * 100.0
                AS percentage
        FROM cell_counts
        JOIN totals
            ON totals.sample_id = cell_counts.sample_id
        JOIN samples
            ON samples.sample_id = cell_counts.sample_id
        JOIN cell_populations
            ON cell_populations.cell_population_id = cell_counts.cell_population_id
        ORDER BY
            samples.sample_id,
            cell_populations.cell_population_id
    """


def write_summary_table(connection: sqlite3.Connection, output_path: Path) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    rows_written = 0

    with output_path.open("w", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=SUMMARY_COLUMNS)
        writer.writeheader()

        for row in connection.execute(summary_query()):
            writer.writerow({column: row[column] for column in SUMMARY_COLUMNS})
            rows_written += 1

    return rows_written


def filtered_sample_metadata(connection: sqlite3.Connection) -> dict[str, str]:
    """Return sample_code -> response for the Part 3 cohort.

    The cohort filter lives in SQL because condition, treatment, sample type,
    and response are normalized clinical attributes in the database. The
    relative-frequency values are then read from the Part 2 summary CSV.
    """
    query = """
        SELECT
            samples.sample_code,
            responses.response_name
        FROM samples
        JOIN subjects
            ON subjects.subject_id = samples.subject_id
        JOIN conditions
            ON conditions.condition_id = subjects.condition_id
        JOIN treatments
            ON treatments.treatment_id = subjects.treatment_id
        JOIN responses
            ON responses.response_id = subjects.response_id
        JOIN sample_types
            ON sample_types.sample_type_id = samples.sample_type_id
        WHERE conditions.condition_name = 'melanoma'
            AND treatments.treatment_name = 'miraclib'
            AND sample_types.sample_type_name = 'PBMC'
            AND responses.response_name IN ('yes', 'no')
        ORDER BY samples.sample_id
    """
    return {
        row["sample_code"]: row["response_name"] for row in connection.execute(query)
    }


def read_part3_groups(
    summary_path: Path,
    sample_responses: dict[str, str],
) -> dict[str, dict[str, list[float]]]:
    """Read summary percentages and group them by population and response.

    Percentages are relative frequencies: count / total_count * 100. The
    Mann-Whitney U test below compares the distribution of those frequencies
    between independent responder and non-responder sample groups.
    """
    if not summary_path.exists():
        raise FileNotFoundError(f"Summary table not found: {summary_path}")

    grouped: dict[str, dict[str, list[float]]] = {}
    with summary_path.open(newline="") as summary_file:
        reader = csv.DictReader(summary_file)
        if reader.fieldnames != SUMMARY_COLUMNS:
            raise ValueError(
                "Unexpected summary table columns. "
                f"Expected {SUMMARY_COLUMNS}, received {reader.fieldnames}."
            )

        for row in reader:
            response = sample_responses.get(row["sample"])
            if response is None:
                continue

            population = row["population"]
            grouped.setdefault(population, {"yes": [], "no": []})
            grouped[population][response].append(float(row["percentage"]))

    return grouped


def mann_whitney_p_value(responder_values: list[float], non_responder_values: list[float]) -> float:
    """Run a two-sided Mann-Whitney U test for non-normal independent groups."""
    if not responder_values or not non_responder_values:
        return float("nan")

    result = mannwhitneyu(
        responder_values,
        non_responder_values,
        alternative="two-sided",
        method="auto",
    )
    return float(result.pvalue)


def write_significance_results(
    grouped_percentages: dict[str, dict[str, list[float]]],
    output_path: Path,
    alpha: float = ALPHA,
) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    rows_written = 0

    with output_path.open("w", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=SIGNIFICANCE_COLUMNS)
        writer.writeheader()

        for population in sorted(grouped_percentages):
            responder_values = grouped_percentages[population]["yes"]
            non_responder_values = grouped_percentages[population]["no"]
            p_value = mann_whitney_p_value(responder_values, non_responder_values)
            writer.writerow(
                {
                    "population": population,
                    "responder_n": len(responder_values),
                    "non_responder_n": len(non_responder_values),
                    "p_value": p_value,
                    "significant": p_value < alpha,
                }
            )
            rows_written += 1

    return rows_written


def write_boxplot(
    grouped_percentages: dict[str, dict[str, list[float]]],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    populations = sorted(grouped_percentages)
    if not populations:
        raise ValueError("No Part 3 data available for plotting.")

    fig, axes = plt.subplots(
        1,
        len(populations),
        figsize=(3.2 * len(populations), 5),
        sharey=True,
        constrained_layout=True,
    )
    if len(populations) == 1:
        axes = [axes]

    for axis, population in zip(axes, populations):
        responder_values = grouped_percentages[population]["yes"]
        non_responder_values = grouped_percentages[population]["no"]
        axis.boxplot(
            [responder_values, non_responder_values],
            tick_labels=["yes", "no"],
            patch_artist=True,
            boxprops={"facecolor": "#8ecae6", "edgecolor": "#1f2933"},
            medianprops={"color": "#d62828", "linewidth": 1.6},
            whiskerprops={"color": "#1f2933"},
            capprops={"color": "#1f2933"},
        )
        axis.set_title(population)
        axis.set_xlabel("response")
        axis.grid(axis="y", alpha=0.25)

    axes[0].set_ylabel("relative frequency (%)")
    fig.suptitle("Melanoma PBMC miraclib: responders vs non-responders")
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def run_part3(
    connection: sqlite3.Connection,
    summary_path: Path,
    boxplot_path: Path,
    significance_path: Path,
) -> tuple[int, int]:
    sample_responses = filtered_sample_metadata(connection)
    grouped_percentages = read_part3_groups(summary_path, sample_responses)
    write_boxplot(grouped_percentages, boxplot_path)
    significance_rows = write_significance_results(grouped_percentages, significance_path)
    return len(sample_responses), significance_rows


def baseline_melanoma_miraclib_pbmc_where_clause() -> str:
    """Shared Part 4 cohort filter.

    The baseline cohort is defined using normalized database dimensions:
    melanoma condition, miraclib treatment, PBMC sample type, and treatment
    time zero. Keeping this in one function makes future dashboard queries use
    the exact same cohort definition as the report.
    """
    return """
        conditions.condition_name = 'melanoma'
        AND treatments.treatment_name = 'miraclib'
        AND sample_types.sample_type_name = 'PBMC'
        AND samples.time_from_treatment_start = 0
    """


def part4_base_joins() -> str:
    """Return the joins needed by Part 4 cohort-level queries."""
    return """
        FROM samples
        JOIN subjects
            ON subjects.subject_id = samples.subject_id
        JOIN projects
            ON projects.project_id = subjects.project_id
        JOIN conditions
            ON conditions.condition_id = subjects.condition_id
        JOIN treatments
            ON treatments.treatment_id = subjects.treatment_id
        JOIN responses
            ON responses.response_id = subjects.response_id
        JOIN sample_types
            ON sample_types.sample_type_id = samples.sample_type_id
    """


def sample_count_per_project(connection: sqlite3.Connection) -> list[dict[str, int | str]]:
    """Count baseline melanoma/PBMC/miraclib samples within each project."""
    query = f"""
        SELECT
            projects.project_code AS project,
            COUNT(*) AS sample_count
        {part4_base_joins()}
        WHERE {baseline_melanoma_miraclib_pbmc_where_clause()}
        GROUP BY projects.project_code
        ORDER BY projects.project_code
    """
    return [dict(row) for row in connection.execute(query)]


def response_counts(connection: sqlite3.Connection) -> list[dict[str, int | str]]:
    """Count responders and non-responders in the Part 4 baseline cohort."""
    query = f"""
        SELECT
            responses.response_name AS response,
            COUNT(*) AS sample_count
        {part4_base_joins()}
        WHERE {baseline_melanoma_miraclib_pbmc_where_clause()}
            AND responses.response_name IN ('yes', 'no')
        GROUP BY responses.response_name
        ORDER BY responses.response_name
    """
    return [dict(row) for row in connection.execute(query)]


def sex_counts(connection: sqlite3.Connection) -> list[dict[str, int | str]]:
    """Count male and female samples in the Part 4 baseline cohort."""
    query = f"""
        SELECT
            subjects.sex AS sex,
            COUNT(*) AS sample_count
        {part4_base_joins()}
        WHERE {baseline_melanoma_miraclib_pbmc_where_clause()}
        GROUP BY subjects.sex
        ORDER BY subjects.sex
    """
    return [dict(row) for row in connection.execute(query)]


def average_baseline_b_cell_count_for_male_responders(
    connection: sqlite3.Connection,
) -> float | None:
    """Average B-cell counts for melanoma male responders at baseline.

    This query joins the sample-level cohort to the long cell_counts fact table
    and restricts the population dimension to b_cell before averaging raw cell
    counts. It intentionally uses counts, not percentages, because Part 4 asks
    for average B-cell count.
    """
    query = f"""
        SELECT
            AVG(cell_counts.count) AS average_b_cell_count
        {part4_base_joins()}
        JOIN cell_counts
            ON cell_counts.sample_id = samples.sample_id
        JOIN cell_populations
            ON cell_populations.cell_population_id =
                cell_counts.cell_population_id
        WHERE {baseline_melanoma_miraclib_pbmc_where_clause()}
            AND subjects.sex = 'M'
            AND responses.response_name = 'yes'
            AND cell_populations.population_name = 'b_cell'
    """
    row = connection.execute(query).fetchone()
    if row is None or row["average_b_cell_count"] is None:
        return None
    return float(row["average_b_cell_count"])


def build_part4_results(connection: sqlite3.Connection) -> dict[str, object]:
    """Collect all Part 4 values for report generation and dashboard reuse."""
    return {
        "sample_count_per_project": sample_count_per_project(connection),
        "response_counts": response_counts(connection),
        "sex_counts": sex_counts(connection),
        "average_b_cell_male_responders": (
            average_baseline_b_cell_count_for_male_responders(connection)
        ),
    }


def write_part4_results(results: dict[str, object], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    average_b_cell = results["average_b_cell_male_responders"]
    average_text = "NA" if average_b_cell is None else f"{average_b_cell:.6f}"

    with output_path.open("w", newline="") as output_file:
        output_file.write("Part 4 Results\n")
        output_file.write("Cohort: melanoma PBMC baseline samples treated with miraclib\n\n")

        output_file.write("Sample count per project\n")
        output_file.write("project,sample_count\n")
        for row in results["sample_count_per_project"]:
            output_file.write(f"{row['project']},{row['sample_count']}\n")

        output_file.write("\nResponder vs non-responder counts\n")
        output_file.write("response,sample_count\n")
        for row in results["response_counts"]:
            output_file.write(f"{row['response']},{row['sample_count']}\n")

        output_file.write("\nMale vs female counts\n")
        output_file.write("sex,sample_count\n")
        for row in results["sex_counts"]:
            output_file.write(f"{row['sex']},{row['sample_count']}\n")

        output_file.write("\nAverage B-cell count for melanoma male responders at baseline\n")
        output_file.write(f"average_b_cell_count,{average_text}\n")


def run_part4(
    connection: sqlite3.Connection,
    output_path: Path,
) -> dict[str, object]:
    results = build_part4_results(connection)
    write_part4_results(results, output_path)
    return results


def main() -> None:
    args = parse_args()
    database_path = args.database.resolve()
    summary_path = args.summary_output.resolve()
    boxplot_path = args.boxplot_output.resolve()
    significance_path = args.significance_output.resolve()
    part4_path = args.part4_output.resolve()

    connection = connect_read_only(database_path)
    try:
        summary_rows = write_summary_table(connection, summary_path)
        cohort_samples, significance_rows = run_part3(
            connection,
            summary_path,
            boxplot_path,
            significance_path,
        )
        part4_results = run_part4(connection, part4_path)
    finally:
        connection.close()

    print(f"Read database: {database_path}")
    print(f"Wrote summary table: {summary_path}")
    print(f"Summary rows: {summary_rows}")
    print(f"Part 3 cohort samples: {cohort_samples}")
    print(f"Wrote boxplot: {boxplot_path}")
    print(f"Wrote significance results: {significance_path}")
    print(f"Significance rows: {significance_rows}")
    print(f"Wrote Part 4 results: {part4_path}")
    print(
        "Part 4 project rows: "
        f"{len(part4_results['sample_count_per_project'])}"
    )


if __name__ == "__main__":
    main()
