#!/usr/bin/env bash
# ================================================================
# Demonstration Script for the Data Explorer
# Authors: Dr Ardita Shkurti
# Email: ardita.shkurti@stfc.ac.uk
# License: 2-clause BSD License
# Copyright: 2025 UKRI STFC
#
# This script demonstrates how to run the dataExplorer.py tool
# in different configurations to explore various features.
# ================================================================

# Ensure the script exits on any command failure
set -e

# Define base paths
SCRIPT="dataExplorer.py"
OUTPUT_DIR="./outputs_of_run_script"

# Create the outputs directory if it doesn't exist
mkdir -p "$OUTPUT_DIR"

echo "================================================================"
echo " [1] Run in demo mode with default arguments"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" --output "$OUTPUT_DIR"

echo "================================================================"
echo " [2] Run with a specific SMILES (sulfoximine example) and phase La"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" \
  --input ./demo_data/sample_db.json \
  --smiles "N=S(=O)(C)CCCCCCCCCCCC" \
  --phase "La" \
  --output "$OUTPUT_DIR"

echo "================================================================"
echo " [3] Query for a different phase (L1) from same dataset"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" \
  --input ./demo_data/sample_db.json \
  --smiles "N=S(=O)(C)CCCCCCCCCCCC" \
  --phase "L1" \
  --output "$OUTPUT_DIR"

echo "================================================================"
echo " [4] Explore another SMILES from the demo dataset"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" \
  --input ./demo_data/sample_db.json \
  --smiles "C12CCCCC1C(=O)NC2=O" \
  --phase "La" \
  --output "$OUTPUT_DIR"

echo "================================================================"
echo " [5] Demonstrate timestamped (no overwrite) run"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" \
  --input ./demo_data/sample_db.json \
  --smiles "C12CCCCC1C(=O)NC2=O" \
  --phase "L1" \
  --output "$OUTPUT_DIR" \
  --no_overwrite

echo "================================================================"
echo " [6] Test handling of non-existent phase (edge case)"
echo "----------------------------------------------------------------"
python3 "$SCRIPT" \
  --input ./demo_data/sample_db.json \
  --smiles "N=S(=O)(C)CCCCCCCCCCCC" \
  --phase "XYZ" \
  --output "$OUTPUT_DIR"

echo "================================================================"
echo "All test runs completed successfully."
echo "Results saved under: $OUTPUT_DIR"
echo "================================================================"
