#!/usr/bin/env python3
"""Streamlit dashboard for the Teiko assessment outputs.

Run with:
    streamlit run dashboard.py

The dashboard is intentionally presentation-only. It reads artifacts generated
by analyze.py and lightweight dataset statistics from SQLite without changing
any analysis logic.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import streamlit as st


REPO_ROOT = Path(__file__).resolve().parent
DATABASE_PATH = REPO_ROOT / "cell-count.db"
OUTPUTS_DIR = REPO_ROOT / "outputs"
SUMMARY_PATH = OUTPUTS_DIR / "summary_table.csv"
SIGNIFICANCE_PATH = OUTPUTS_DIR / "significance_results.csv"
BOXPLOT_PATH = OUTPUTS_DIR / "responder_vs_nonresponder_boxplot.png"
PART4_PATH = OUTPUTS_DIR / "part4_results.txt"
ALPHA = 0.05


@st.cache_data
def load_csv(path: Path) -> pd.DataFrame:
    """Load generated CSV artifacts with Streamlit caching."""
    return pd.read_csv(path)


@st.cache_data
def load_part4_results(path: Path) -> dict[str, pd.DataFrame | float | None]:
    """Parse the Part 4 text artifact into dashboard-friendly tables."""
    sections: dict[str, list[str]] = {}
    current_section: str | None = None

    for line in path.read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("Part 4") or stripped.startswith("Cohort:"):
            continue
        if "," not in stripped:
            current_section = stripped
            sections[current_section] = []
            continue
        if current_section is not None:
            sections[current_section].append(stripped)

    def section_to_frame(section_name: str) -> pd.DataFrame:
        lines = sections.get(section_name, [])
        if not lines:
            return pd.DataFrame()
        header = lines[0].split(",")
        rows = [line.split(",") for line in lines[1:]]
        frame = pd.DataFrame(rows, columns=header)
        if "sample_count" in frame.columns:
            frame["sample_count"] = frame["sample_count"].astype(int)
        return frame

    average_lines = sections.get(
        "Average B-cell count for melanoma male responders at baseline", []
    )
    average_b_cell = None
    if average_lines:
        _, value = average_lines[0].split(",", maxsplit=1)
        average_b_cell = float(value)

    return {
        "project_counts": section_to_frame("Sample count per project"),
        "response_counts": section_to_frame("Responder vs non-responder counts"),
        "sex_counts": section_to_frame("Male vs female counts"),
        "average_b_cell_count": average_b_cell,
    }


@st.cache_data
def dataset_statistics(database_path: Path) -> dict[str, int]:
    """Read high-level dataset statistics from the normalized SQLite database."""
    uri = f"file:{database_path.resolve()}?mode=ro"
    with sqlite3.connect(uri, uri=True) as connection:
        return {
            "projects": connection.execute("SELECT COUNT(*) FROM projects").fetchone()[0],
            "subjects": connection.execute("SELECT COUNT(*) FROM subjects").fetchone()[0],
            "samples": connection.execute("SELECT COUNT(*) FROM samples").fetchone()[0],
            "cell_count_rows": connection.execute(
                "SELECT COUNT(*) FROM cell_counts"
            ).fetchone()[0],
            "cell_populations": connection.execute(
                "SELECT COUNT(*) FROM cell_populations"
            ).fetchone()[0],
        }


def population_label(population: str) -> str:
    """Format database population names for dashboard display only."""
    labels = {
        "b_cell": "B-cell",
        "cd4_t_cell": "CD4 T-cell",
        "cd8_t_cell": "CD8 T-cell",
        "monocyte": "Monocyte",
        "nk_cell": "NK cell",
    }
    return labels.get(population, population.replace("_", " ").title())


def as_boolean(value: object) -> bool:
    """Normalize CSV boolean values without changing the source dataframe."""
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() == "true"


def significance_display_frame(significance: pd.DataFrame) -> pd.DataFrame:
    """Create a presentation copy with human-friendly significance labels."""
    display = significance.copy()
    display["population"] = display["population"].map(population_label)
    display["significant"] = display["significant"].map(
        lambda value: "Significant" if as_boolean(value) else "Not Significant"
    )
    return display


def response_group_sizes(significance: pd.DataFrame) -> tuple[int, int]:
    """Read responder and non-responder cohort sizes from significance output."""
    if significance.empty:
        return 0, 0
    first_row = significance.iloc[0]
    return int(first_row["responder_n"]), int(first_row["non_responder_n"])


def response_analysis_summary(significance: pd.DataFrame) -> str:
    """Generate a concise interpretation from significance_results.csv."""
    significant_rows = significance[
        significance["significant"].map(as_boolean)
    ].sort_values("p_value")

    if significant_rows.empty:
        return (
            "Among melanoma PBMC samples treated with miraclib, no immune cell "
            "population showed a statistically significant difference between "
            "responders and non-responders "
            f"(Mann-Whitney U test, alpha = {ALPHA})."
        )

    formatted_results = [
        (population_label(row.population), float(row.p_value))
        for row in significant_rows.itertuples(index=False)
    ]
    if len(formatted_results) == 1:
        population, p_value = formatted_results[0]
        return (
            "Among melanoma PBMC samples treated with miraclib, only "
            f"{population} relative frequencies showed a statistically "
            "significant difference between responders and non-responders "
            f"(p = {p_value:.4f}, Mann-Whitney U test, alpha = {ALPHA})."
        )

    significant_text = ", ".join(
        f"{population} (p = {p_value:.4f})"
        for population, p_value in formatted_results
    )

    return (
        "Among melanoma PBMC samples treated with miraclib, "
        f"these relative frequencies showed statistically significant "
        f"differences between responders and non-responders: {significant_text} "
        f"(Mann-Whitney U test, alpha = {ALPHA})."
    )


def render_download_buttons() -> None:
    """Expose generated analysis outputs without recalculating them."""
    st.sidebar.subheader("Downloads")
    downloads = [
        ("Summary table", SUMMARY_PATH, "text/csv"),
        ("Significance results", SIGNIFICANCE_PATH, "text/csv"),
        ("Part 4 results", PART4_PATH, "text/plain"),
    ]
    for label, path, mime_type in downloads:
        st.sidebar.download_button(
            label=label,
            data=path.read_bytes(),
            file_name=path.name,
            mime=mime_type,
            width="stretch",
        )


def require_files(paths: list[Path]) -> None:
    """Stop early with a clear message if generated artifacts are missing."""
    missing = [path for path in paths if not path.exists()]
    if missing:
        st.error(
            "Missing required generated files. Run `python3 analyze.py` first.\n\n"
            + "\n".join(f"- {path}" for path in missing)
        )
        st.stop()


def render_data_overview(summary: pd.DataFrame, stats: dict[str, int]) -> None:
    """Display Part 2 summary rows and database-level dataset statistics."""
    st.header("Data Overview")

    metric_columns = st.columns(5)
    metric_columns[0].metric("Projects", f"{stats['projects']:,}")
    metric_columns[1].metric("Subjects", f"{stats['subjects']:,}")
    metric_columns[2].metric("Samples", f"{stats['samples']:,}")
    metric_columns[3].metric("Cell Count Rows", f"{stats['cell_count_rows']:,}")
    metric_columns[4].metric("Populations", f"{stats['cell_populations']:,}")

    st.subheader("Summary Table")
    st.dataframe(summary, width="stretch", height=420)


def render_response_analysis(significance: pd.DataFrame) -> None:
    """Display Part 3 responder/non-responder plot and p-value table."""
    st.header("Response Analysis")

    responder_n, non_responder_n = response_group_sizes(significance)
    metric_columns = st.columns(2)
    metric_columns[0].metric("Responders", f"{responder_n:,}")
    metric_columns[1].metric("Non-Responders", f"{non_responder_n:,}")

    st.subheader("Analysis Summary")
    st.write(response_analysis_summary(significance))

    st.subheader("Responder vs Non-Responder Boxplot")
    st.image(str(BOXPLOT_PATH), width="stretch")

    st.subheader("Significance Results")
    st.dataframe(
        significance_display_frame(significance),
        width="stretch",
        hide_index=True,
    )


def render_baseline_analysis(part4: dict[str, pd.DataFrame | float | None]) -> None:
    """Display Part 4 baseline cohort counts and the B-cell summary metric."""
    st.header("Baseline Cohort Analysis")
    st.caption("Cohort: melanoma PBMC baseline samples treated with miraclib")

    project_counts = part4["project_counts"]
    response_counts = part4["response_counts"]
    sex_counts = part4["sex_counts"]
    average_b_cell = part4["average_b_cell_count"]

    st.subheader("Average B-cell Count")
    if average_b_cell is None:
        st.metric("Melanoma male responders at baseline", "NA")
    else:
        st.metric("Melanoma male responders at baseline", f"{average_b_cell:,.2f}")

    left, middle, right = st.columns(3)
    with left:
        st.subheader("Project Counts")
        st.dataframe(project_counts, width="stretch", hide_index=True)
    with middle:
        st.subheader("Response Counts")
        st.dataframe(response_counts, width="stretch", hide_index=True)
    with right:
        st.subheader("Sex Counts")
        st.dataframe(sex_counts, width="stretch", hide_index=True)


def main() -> None:
    st.set_page_config(
        page_title="Teiko Clinical Trial Dashboard",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    st.title("Teiko Clinical Trial Dashboard")

    require_files(
        [DATABASE_PATH, SUMMARY_PATH, SIGNIFICANCE_PATH, BOXPLOT_PATH, PART4_PATH]
    )

    summary = load_csv(SUMMARY_PATH)
    significance = load_csv(SIGNIFICANCE_PATH)
    part4 = load_part4_results(PART4_PATH)
    stats = dataset_statistics(DATABASE_PATH)
    render_download_buttons()

    section = st.sidebar.radio(
        "Section",
        ["Data Overview", "Response Analysis", "Baseline Cohort Analysis"],
    )

    if section == "Data Overview":
        render_data_overview(summary, stats)
    elif section == "Response Analysis":
        render_response_analysis(significance)
    else:
        render_baseline_analysis(part4)


if __name__ == "__main__":
    main()
