"""
testDataExplorer.py
----------------------

Description:
Tool for validating the functionality of 'dataExplorer.py'.
It ensures correct behaviour for:
- Database loading and demo creation
- SMILES querying
- Phase probability extraction and phase filtering
- Compound type counting
- CSV output writing

Authors: Dr Ardita Shkurti
Email: ardita.shkurti@stfc.ac.uk
License: 2-clause BSD License
Copyright: 2025 UKRI STFC
"""

import pytest
import numpy as np
from pathlib import Path
import pandas as pd
from dataExplorer import (
    create_demo_db,
    load_database,
    find_by_smiles,
    extract_phase_prob,
    has_phase_state,
    query_compounds_with_phase,
    count_compound_types,
    results_to_csv,
)


@pytest.fixture(scope="session")
def demo_db_path():
    """Fixture that generates and returns a path to the demo database."""
    path = create_demo_db()
    assert Path(path).exists(), "Demo DB file was not created."
    return path


@pytest.fixture(scope="session")
def db(demo_db_path):
    """Fixture to load the demo database."""
    data = load_database(demo_db_path)
    assert isinstance(data, list), "Loaded DB should be a list."
    assert len(data) >= 2, "Expected at least 2 demo entries."
    return data


def test_find_by_smiles(db):
    smiles = "N=S(=O)(C)CCCCCCCCCCCC"
    matches = find_by_smiles(db, smiles)
    assert len(matches) == 1, "SMILES query did not return the expected entry."


def test_extract_phase_prob(db):
    entry = db[0]
    arr = extract_phase_prob(entry, "La")
    assert isinstance(arr, np.ndarray), "Extracted data should be a numpy array."
    assert len(arr) > 0, "Array should not be empty."


def test_has_phase_state(db):
    entry = db[0]
    result = has_phase_state(entry, "La")
    assert isinstance(result, bool), "Should return a boolean flag."


def test_query_compounds_with_phase(db):
    hits = query_compounds_with_phase(db, "La")
    assert len(hits) > 0, "Should find at least one compound with 'La' phase."


def test_count_compound_types(db):
    counts = count_compound_types(db)
    assert isinstance(counts, dict), "Counts should be returned as a dictionary."
    assert "Non-ionic" in counts or "non-ionic" in str(counts), "Expected 'Non-ionic' key in type counts."


def test_results_to_csv(tmp_path, db):
    csv_path = tmp_path / "results.csv"
    rows = [{"id": i, "Name": e.get("Name")} for i, e in enumerate(db, 1)]
    results_to_csv(rows, csv_path)
    assert csv_path.exists(), "CSV file should be created."
    df = pd.read_csv(csv_path)
    assert len(df) == len(rows), "CSV should contain all written rows."


def test_combined_pipeline(db):
    """End-to-end logic check combining main functional parts."""
    smiles = "N=S(=O)(C)CCCCCCCCCCCC"
    phase_label = "La"
    matches = find_by_smiles(db, smiles)
    assert len(matches) == 1, "SMILES not found in combined test."
    phase_hits = query_compounds_with_phase(db, phase_label)
    assert len(phase_hits) > 0, "No phase hits found in combined test."
    for e in phase_hits:
        arr = extract_phase_prob(e, phase_label)
        assert arr is not None, "Phase data missing in combined pipeline."


def test_demo_file_and_structure(demo_db_path):
    """Ensures that demo DB file and folder structure are valid."""
    assert Path(demo_db_path).exists(), "Demo DB file missing."
    parent = Path(demo_db_path).parent
    assert parent.name == "demo_data", "Expected demo data folder."
