#!/usr/bin/env python3
"""Create and load the normalized clinical trial SQLite database.

The source CSV stores one row per sample and one column per cell population.
The database normalizes that into stable clinical entities plus a long
cell_counts fact table so new projects, samples, and cell populations can be
added without changing the schema.
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
from pathlib import Path
from typing import Iterable


REPO_ROOT = Path(__file__).resolve().parent
DEFAULT_DATABASE_PATH = REPO_ROOT / "cell-count.db"
EXPECTED_COLUMNS = [
    "project",
    "subject",
    "condition",
    "age",
    "sex",
    "treatment",
    "response",
    "sample",
    "sample_type",
    "time_from_treatment_start",
    "b_cell",
    "cd8_t_cell",
    "cd4_t_cell",
    "nk_cell",
    "monocyte",
]
CELL_COUNT_COLUMNS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]


def default_csv_path() -> Path:
    """Prefer the requested data path, while supporting the current repo layout."""
    data_path = REPO_ROOT / "data" / "cell-count.csv"
    if data_path.exists():
        return data_path
    return REPO_ROOT / "db" / "cell-count.csv"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create and load the normalized cell-count SQLite database."
    )
    parser.add_argument(
        "--csv",
        type=Path,
        default=default_csv_path(),
        help="Path to the source CSV. Defaults to data/cell-count.csv, then db/cell-count.csv.",
    )
    parser.add_argument(
        "--database",
        type=Path,
        default=DEFAULT_DATABASE_PATH,
        help="SQLite database path to create. Defaults to ./cell-count.db.",
    )
    return parser.parse_args()


def connect(database_path: Path) -> sqlite3.Connection:
    database_path.parent.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(database_path)
    connection.execute("PRAGMA foreign_keys = ON")
    connection.execute("PRAGMA journal_mode = WAL")
    return connection


def create_schema(connection: sqlite3.Connection) -> None:
    """Create normalized tables and indexes.

    Lookup tables keep low-cardinality clinical values canonical. The sample
    measurement columns are modeled as rows in cell_counts because that shape
    scales to additional populations and supports aggregate queries cleanly.
    """
    connection.executescript(
        """
        DROP TABLE IF EXISTS cell_counts;
        DROP TABLE IF EXISTS samples;
        DROP TABLE IF EXISTS subjects;
        DROP TABLE IF EXISTS cell_populations;
        DROP TABLE IF EXISTS sample_types;
        DROP TABLE IF EXISTS responses;
        DROP TABLE IF EXISTS treatments;
        DROP TABLE IF EXISTS conditions;
        DROP TABLE IF EXISTS projects;

        CREATE TABLE projects (
            project_id INTEGER PRIMARY KEY,
            project_code TEXT NOT NULL UNIQUE
        );

        CREATE TABLE conditions (
            condition_id INTEGER PRIMARY KEY,
            condition_name TEXT NOT NULL UNIQUE
        );

        CREATE TABLE treatments (
            treatment_id INTEGER PRIMARY KEY,
            treatment_name TEXT NOT NULL UNIQUE
        );

        CREATE TABLE responses (
            response_id INTEGER PRIMARY KEY,
            response_name TEXT NOT NULL UNIQUE
        );

        CREATE TABLE sample_types (
            sample_type_id INTEGER PRIMARY KEY,
            sample_type_name TEXT NOT NULL UNIQUE
        );

        CREATE TABLE cell_populations (
            cell_population_id INTEGER PRIMARY KEY,
            population_name TEXT NOT NULL UNIQUE
        );

        CREATE TABLE subjects (
            subject_id INTEGER PRIMARY KEY,
            project_id INTEGER NOT NULL,
            subject_code TEXT NOT NULL,
            condition_id INTEGER NOT NULL,
            age INTEGER NOT NULL CHECK (age >= 0),
            sex TEXT NOT NULL CHECK (sex IN ('F', 'M')),
            treatment_id INTEGER NOT NULL,
            response_id INTEGER,
            FOREIGN KEY (project_id) REFERENCES projects(project_id),
            FOREIGN KEY (condition_id) REFERENCES conditions(condition_id),
            FOREIGN KEY (treatment_id) REFERENCES treatments(treatment_id),
            FOREIGN KEY (response_id) REFERENCES responses(response_id),
            -- Subject identifiers are scoped to projects for future studies
            -- where separate projects may reuse the same local subject code.
            UNIQUE (project_id, subject_code)
        );

        CREATE TABLE samples (
            sample_id INTEGER PRIMARY KEY,
            subject_id INTEGER NOT NULL,
            sample_code TEXT NOT NULL,
            sample_type_id INTEGER NOT NULL,
            time_from_treatment_start INTEGER NOT NULL
                CHECK (time_from_treatment_start >= 0),
            FOREIGN KEY (subject_id) REFERENCES subjects(subject_id),
            FOREIGN KEY (sample_type_id) REFERENCES sample_types(sample_type_id),
            -- Sample codes often come from project-specific lab systems, so
            -- they are scoped by subject rather than treated as globally unique.
            UNIQUE (subject_id, sample_code),
            UNIQUE (subject_id, sample_type_id, time_from_treatment_start)
        );

        CREATE TABLE cell_counts (
            sample_id INTEGER NOT NULL,
            cell_population_id INTEGER NOT NULL,
            count INTEGER NOT NULL CHECK (count >= 0),
            PRIMARY KEY (sample_id, cell_population_id),
            FOREIGN KEY (sample_id) REFERENCES samples(sample_id) ON DELETE CASCADE,
            FOREIGN KEY (cell_population_id)
                REFERENCES cell_populations(cell_population_id)
        );

        CREATE INDEX idx_subjects_project ON subjects(project_id);
        CREATE INDEX idx_subjects_condition ON subjects(condition_id);
        CREATE INDEX idx_samples_subject ON samples(subject_id);
        CREATE INDEX idx_samples_type_time
            ON samples(sample_type_id, time_from_treatment_start);
        CREATE INDEX idx_cell_counts_population
            ON cell_counts(cell_population_id);
        """
    )


def validate_columns(fieldnames: list[str] | None) -> None:
    if fieldnames != EXPECTED_COLUMNS:
        raise ValueError(
            "Unexpected CSV columns. "
            f"Expected {EXPECTED_COLUMNS}, received {fieldnames}."
        )


def require_text(row: dict[str, str], column: str) -> str:
    value = row[column].strip()
    if not value:
        raise ValueError(f"Missing required value for column '{column}'.")
    return value


def optional_text(row: dict[str, str], column: str) -> str | None:
    value = row[column].strip()
    return value or None


def parse_nonnegative_int(row: dict[str, str], column: str) -> int:
    raw_value = require_text(row, column)
    value = int(raw_value)
    if value < 0:
        raise ValueError(f"Column '{column}' must be nonnegative, got {value}.")
    return value


def get_or_create_id(
    connection: sqlite3.Connection,
    table: str,
    id_column: str,
    value_column: str,
    value: str,
    cache: dict[tuple[str, str], int],
) -> int:
    cache_key = (table, value)
    if cache_key in cache:
        return cache[cache_key]

    connection.execute(
        f"INSERT OR IGNORE INTO {table} ({value_column}) VALUES (?)", (value,)
    )
    row = connection.execute(
        f"SELECT {id_column} FROM {table} WHERE {value_column} = ?", (value,)
    ).fetchone()
    if row is None:
        raise RuntimeError(f"Failed to load lookup value {table}.{value_column}={value}")

    cache[cache_key] = int(row[0])
    return cache[cache_key]


def get_or_create_subject_id(
    connection: sqlite3.Connection,
    row: dict[str, str],
    project_id: int,
    condition_id: int,
    treatment_id: int,
    response_id: int | None,
    cache: dict[tuple[int, str], int],
) -> int:
    subject_code = require_text(row, "subject")
    cache_key = (project_id, subject_code)
    if cache_key in cache:
        return cache[cache_key]

    age = parse_nonnegative_int(row, "age")
    sex = require_text(row, "sex")
    connection.execute(
        """
        INSERT OR IGNORE INTO subjects (
            project_id,
            subject_code,
            condition_id,
            age,
            sex,
            treatment_id,
            response_id
        )
        VALUES (?, ?, ?, ?, ?, ?, ?)
        """,
        (project_id, subject_code, condition_id, age, sex, treatment_id, response_id),
    )
    existing = connection.execute(
        """
        SELECT subject_id, condition_id, age, sex, treatment_id, response_id
        FROM subjects
        WHERE project_id = ? AND subject_code = ?
        """,
        (project_id, subject_code),
    ).fetchone()
    if existing is None:
        raise RuntimeError(f"Failed to load subject '{subject_code}'.")

    expected = (condition_id, age, sex, treatment_id, response_id)
    actual = tuple(existing[1:])
    if actual != expected:
        raise ValueError(
            f"Conflicting clinical attributes for subject '{subject_code}'. "
            f"Expected {expected}, found {actual}."
        )

    cache[cache_key] = int(existing[0])
    return cache[cache_key]


def insert_sample(
    connection: sqlite3.Connection,
    row: dict[str, str],
    subject_id: int,
    sample_type_id: int,
) -> int:
    sample_code = require_text(row, "sample")
    time_from_treatment_start = parse_nonnegative_int(
        row, "time_from_treatment_start"
    )
    cursor = connection.execute(
        """
        INSERT INTO samples (
            subject_id,
            sample_code,
            sample_type_id,
            time_from_treatment_start
        )
        VALUES (?, ?, ?, ?)
        """,
        (subject_id, sample_code, sample_type_id, time_from_treatment_start),
    )
    return int(cursor.lastrowid)


def insert_cell_counts(
    connection: sqlite3.Connection,
    row: dict[str, str],
    sample_id: int,
    population_ids: dict[str, int],
) -> None:
    records = [
        (sample_id, population_ids[column], parse_nonnegative_int(row, column))
        for column in CELL_COUNT_COLUMNS
    ]
    connection.executemany(
        """
        INSERT INTO cell_counts (sample_id, cell_population_id, count)
        VALUES (?, ?, ?)
        """,
        records,
    )


def load_rows(connection: sqlite3.Connection, rows: Iterable[dict[str, str]]) -> int:
    lookup_cache: dict[tuple[str, str], int] = {}
    subject_cache: dict[tuple[int, str], int] = {}
    population_ids = {
        column: get_or_create_id(
            connection,
            "cell_populations",
            "cell_population_id",
            "population_name",
            column,
            lookup_cache,
        )
        for column in CELL_COUNT_COLUMNS
    }

    loaded_rows = 0
    for row in rows:
        project_id = get_or_create_id(
            connection,
            "projects",
            "project_id",
            "project_code",
            require_text(row, "project"),
            lookup_cache,
        )
        condition_id = get_or_create_id(
            connection,
            "conditions",
            "condition_id",
            "condition_name",
            require_text(row, "condition"),
            lookup_cache,
        )
        treatment_id = get_or_create_id(
            connection,
            "treatments",
            "treatment_id",
            "treatment_name",
            require_text(row, "treatment"),
            lookup_cache,
        )
        response = optional_text(row, "response")
        response_id = (
            get_or_create_id(
                connection,
                "responses",
                "response_id",
                "response_name",
                response,
                lookup_cache,
            )
            if response is not None
            else None
        )
        sample_type_id = get_or_create_id(
            connection,
            "sample_types",
            "sample_type_id",
            "sample_type_name",
            require_text(row, "sample_type"),
            lookup_cache,
        )
        subject_id = get_or_create_subject_id(
            connection,
            row,
            project_id,
            condition_id,
            treatment_id,
            response_id,
            subject_cache,
        )
        sample_id = insert_sample(connection, row, subject_id, sample_type_id)
        insert_cell_counts(connection, row, sample_id, population_ids)
        loaded_rows += 1

    return loaded_rows


def load_csv(connection: sqlite3.Connection, csv_path: Path) -> int:
    with csv_path.open(newline="") as csv_file:
        reader = csv.DictReader(csv_file)
        validate_columns(reader.fieldnames)
        with connection:
            return load_rows(connection, reader)


def main() -> None:
    args = parse_args()
    csv_path = args.csv.resolve()
    database_path = args.database.resolve()

    if not csv_path.exists():
        raise FileNotFoundError(f"CSV file not found: {csv_path}")

    connection = connect(database_path)
    try:
        create_schema(connection)
        loaded_rows = load_csv(connection, csv_path)
    finally:
        connection.close()

    print(f"Created database: {database_path}")
    print(f"Loaded sample rows: {loaded_rows}")


if __name__ == "__main__":
    main()
