#!/usr/bin/env python3
"""
dataExplorer.py
----------------------

Description:
    Tool for exploring phase-state data of surfactant and compound databases.
    Supports query by SMILES, extraction of phase probabilities, and type statistics.

Usage example:
    python dataExplorer.py --input my_database.json \
        --smiles "N=S(=O)(C)CCCCCCCCCCCC" \
        --phase "La" \
        --output ./outputs

If no --input is provided, runs in demo mode using a sample entry.

Authors: Dr Ardita Shkurti
Email: ardita.shkurti@stfc.ac.uk
License: 2-clause BSD License
Copyright: 2025 UKRI STFC
"""

import os
import sys
import json
import ast
import argparse
import subprocess
from datetime import datetime
from pathlib import Path
from rdkit import Chem

# Dependency handling
def ensure_packages():
    required = ["pandas", "numpy"]
    for pkg in required:
        try:
            __import__(pkg)
        except ImportError:
            print(f"Installing missing package: {pkg}")
            subprocess.check_call([sys.executable, "-m", "pip", "install", pkg])
ensure_packages()

import pandas as pd
import numpy as np

# Utility functions for data parsing and analysis
def parse_possible_list(value):
    if value is None:
        return None
    if isinstance(value, list):
        return value
    if isinstance(value, (int, float)):
        return [value]
    if isinstance(value, str):
        s = value.strip()
        try:
            return json.loads(s)
        except Exception:
            try:
                return ast.literal_eval(s)
            except Exception:
                return None
    return None

def load_database(path):
    with open(path, "r") as f:
        data = json.load(f)
    if isinstance(data, dict):
        # Convert {"1": {...}, "2": {...}} → list of entries with id field
        entries = []
        for k, v in sorted(data.items(), key=lambda x: int(x[0])):
            v["id"] = int(k)
            entries.append(v)
        return entries
    elif isinstance(data, list):
        # Optionally assign sequential ids if missing
        for i, v in enumerate(data, start=1):
            v.setdefault("id", i)
        return data
    else:
        raise ValueError("Unsupported JSON structure: expected list or dict.")

def canonical_smiles(smiles):
    smi = smiles.strip()
    mol = Chem.MolFromSmiles(smi)
    if mol:
        return Chem.MolToSmiles(mol)
    else:
        print(f'Invalid SMILES:\nCould not parse: {smi}')
        return False

def match_smiles(smi1, smi2):
    # takes two inpus smiles smi1 and smi2, ensures they are canonical and returns True if identical
    smi1 = canonical_smiles(smi1)
    smi2 = canonical_smiles(smi2)
    if smi1 and smi2 and smi1==smi2:
        return True
    else:
        return False

def find_by_smiles(db, smiles):
    return [entry for entry in db if match_smiles(entry.get("SMILES"),smiles)]

def extract_phase_prob(entry, phase_label):
    def parse_phase_data(data):
        parsed = parse_possible_list(data)
        if parsed is None:
            return None
        try:
            arr = np.array(parsed, dtype=float)
        except Exception:
            arr = np.array(
                [float(x) if str(x).replace(".", "", 1).replace("-", "", 1).isdigit() else np.nan for x in parsed],
                dtype=float,
            )
        return arr
    data = entry.get("Data") or {}

    if phase_label != "all":
        raw = data.get(phase_label)
        return parse_phase_data(raw)
    else:
        arr_dict = {}
        for phase in data.keys():
            raw = data.get(phase)
            parsed = parse_phase_data(raw)
            if parsed is not None:
                arr_dict[phase] = parsed
        return arr_dict



def has_phase_state(entry, phase_label, threshold=1e-6):
    arr = extract_phase_prob(entry, phase_label)
    if arr is None:
        return False
    return bool(np.nanmax(arr) > threshold)

def query_compounds_with_phase(db, phase_label, threshold=1e-6):
    return [entry for entry in db if has_phase_state(entry, phase_label, threshold)]

def count_compound_types(db, types=("Anionic", "Cationic", "Zwitterionic", "Non-ionic")):
    counts = {t: 0 for t in types}
    counts["Other/Unknown"] = 0
    for e in db:
        t = e.get("Type", "").strip().lower()
        matched = False
        for choice in types:
            if choice.lower() == t:
                counts[choice] += 1
                matched = True
                break
        if not matched:
            counts["Other/Unknown"] += 1
            print(f"Couldn't match type {t} for key {e.get("id")}")
    return counts

def results_to_csv(rows, path):
    if not rows:
        print(f"[INFO] No rows to write to {path}")
        return
    df = pd.DataFrame(rows)
    df.to_csv(path, index=False)
    print(f"[OK] Wrote CSV output to {path}")

# Demo data generator for testing
def create_demo_db():
    sample_entry = {
         "1": {
            "SMILES": "N=S(=O)(C)CCCCCCCCCCCC",
            "State": "incomplete",
            "Name": "Dodecyl Methyl Sulfoximine",
            "Source": "Advances in Liquid Crystals, 1978, 3, 41-98, R.G. Laughlin",
            "Figure": "F3",
            "Purity": "not found",
            "Method": "not found",
            "Labels": [
                ["XTLS", "E+X1"],
                ["N", "La"],
                ["I", "L1"]
            ],
            "Solvent": "water",
            "Type": "non-ionic",
            "headers": [
                "temperature_(degC)",
                "composition_(wt%)",
                "La+L1",
                "E+X1",
                "U",
                "La",
                "La+X1",
                "L1",
                "L1+X1"
            ],
            "Data": {
                "temperature_(degC)": "[-20.0, -10.0, 0.0, 10.0, 20.0]",
                "composition_(wt%)": "[0.0, 25.0, 50.0, 75.0, 100.0]",
                "La": "[0.0, 0.0, 1.0, 1.0, 0.0]",
                "E+X1": "[1.0, 0.0, 0.0, 0.0, 0.0]",
                "L1": "[0.0, 0.0, 0.0, 0.0, 0.0]"
            }
        },
        "2": {
            "SMILES": "C12CCCCC1C(=O)NC2=O",
            "State": "complete",
            "Name": "Cyclohexanecarboxamide",
            "Source": "Journal of Physical Chemistry, 1985, 89, 2001-2005",
            "Figure": "F8",
            "Purity": "95%",
            "Method": "DSC",
            "Labels": [["La"], ["L1"]],
            "Solvent": "ethanol",
            "Type": "non-ionic",
            "headers": [
                "temperature_(degC)",
                "composition_(wt%)",
                "La",
                "L1"
            ],
            "Data": {
                "temperature_(degC)": "[10.0, 20.0, 30.0, 40.0, 50.0]",
                "composition_(wt%)": "[0.0, 25.0, 50.0, 75.0, 100.0]",
                "La": "[0.0, 1.0, 1.0, 0.5, 0.0]",
                "L1": "[0.0, 0.0, 0.5, 1.0, 1.0]"
            }
        }
    }
    os.makedirs("./demo_data", exist_ok=True)
    demo_path = "./demo_data/sample_db.json"
    with open(demo_path, "w") as f:
        json.dump(sample_entry, f, indent=4)
    print(f"[DEMO] Created demo database at {demo_path}")
    return demo_path

# Main logic
def main():
    parser = argparse.ArgumentParser(description="Explore phase-state data from surfactant/compound databases.")
    parser.add_argument("--input", type=str, help="Path to JSON database file.")
    parser.add_argument("--smiles", type=str, required=False, default="all", help="SMILES to search for.")
    parser.add_argument("--phase", type=str, required=False, default="all", help="Phase label to extract probability data for.")
    parser.add_argument("--output", type=str, required=False, default="./outputs", help="Base output directory.")
    parser.add_argument("--no_overwrite", action="store_true", help="If set, saves output in a timestamped subfolder instead of overwriting.")
    args = parser.parse_args()

    # Select database path (demo mode if none provided)
    if args.input:
        input_path = args.input
    else:
        input_path = create_demo_db()
        print("[INFO] Running in demo mode.")

    # Prepare output folder structure
    base_name = Path(input_path).stem
    if args.no_overwrite:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        out_dir = Path(args.output) / f"{base_name}_{timestamp}"
    else:
        out_dir = Path(args.output) / base_name
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Loading database from {input_path}")
    db = load_database(input_path)
    print(f"[INFO] Loaded {len(db)} entries.")

    #  Step 1: Search by SMILES and summarize
    if args.smiles != "all":
        matches = find_by_smiles(db, args.smiles)
        print(f"[INFO] Found {len(matches)} entries matching SMILES: {args.smiles}")
        results_to_csv(matches_summary, matches_csv)
    else:
        matches = db

    matches_summary = [
        {"id": e.get("id"), "SMILES": e.get("SMILES"), "Name": e.get("Name"),
        "Type": e.get("Type"), "Solvent": e.get("Solvent"), "Source": e.get("Source")}
        for e in matches
    ]
    matches_csv = out_dir / "matches_summary.csv"
    results_to_csv(matches_summary, matches_csv)

    # Step 2: Extract probability data for given phase 
    for e in matches:
        probs = extract_phase_prob(e, args.phase)
        if not isinstance(probs, dict):
            print(f"[PHASE] Entry id={e.get('id')} phase='{args.phase}' probs={probs}")
        else:
            for key in probs.keys():
                print(f"[PHASE] Entry id={e.get('id')} phase='{key}' probs={probs[key]}")

    # Step 3: Query compounds containing this phase
    if args.phase != "all":
        found = query_compounds_with_phase(db, args.phase)
        print(f"[INFO] Found {len(found)} compounds containing phase '{args.phase}'.")
    else:
        found = db
        
    query_rows = []
    for e in found:
        arr = extract_phase_prob(e, args.phase)
        if not isinstance(arr, dict):
            max_val = float(np.nanmax(arr)) if arr is not None else None
            n_vals = np.count_nonzero(arr) if arr is not None else None
            query_rows.append({
                "id": e.get("id"),
                "SMILES": e.get("SMILES"),
                "Name": e.get("Name"),
                "Type": e.get("Type"),
                "phase_label": args.phase,
                "max_value": max_val,
                "non_zero_values": n_vals
            })
        else:
            for key in arr.keys():
                max_val = float(np.nanmax(arr[key])) if arr[key] is not None else None
                n_vals = np.count_nonzero(arr[key]) if arr[key] is not None else None
                query_rows.append({
                    "id": e.get("id"),
                    "SMILES": e.get("SMILES"),
                    "Name": e.get("Name"),
                    "Type": e.get("Type"),
                    "phase_label": key,
                    "max_value": max_val,
                    "non_zero_values": n_vals
                })

    query_csv = out_dir / "query_results.csv"
    results_to_csv(query_rows, query_csv)

    # Step 4: Count by ionic type
    type_counts = count_compound_types(found)
    type_counts_df = pd.DataFrame([type_counts])
    type_counts_csv = out_dir / "type_counts.csv"
    type_counts_df.to_csv(type_counts_csv, index=False)
    print(f"[OK] Type counts written to {type_counts_csv}")

    # Step 5: Write summary JSON
    summary_json = out_dir / "query_summary.json"
    summary_data = {
        "input_file": str(input_path),
        "output_dir": str(out_dir),
        "query_smiles": args.smiles,
        "phase_label": args.phase,
        "matches_summary": str(matches_csv),
        "query_results": str(query_csv),
        "type_counts": str(type_counts_csv),
        "type_counts_data": type_counts,
    }
    with open(summary_json, "w") as f:
        json.dump(summary_data, f, indent=2)
    print(f"[DONE] Summary written to {summary_json}")
    print(f"\nAll results saved under: {out_dir.resolve()}\n")

if __name__ == "__main__":
    main()
