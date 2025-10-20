 #  🧪 A Phase Data Explorer: An Intelligent querying and extraction of compound phase-state databases

## 📘 Overview

The *dataExplorer.py* is a Python-based command-line tool for exploring, analysing, and summarising phase-state data associated with chemical compounds or surfactants.
It enables researchers to search compound databases using SMILES string identifiers, extract phase probability data (e.g., La, L1, E, I phases), and generate structured summaries for further analysis.

The tool is ideal for:

* Reviewing literature-derived or experimental phase diagrams;

* Rapidly identifying compounds exhibiting specific phases;

* Aggregating and exporting phase-related statistics for reporting or modeling.

This tool provides a modular set of functions that load and interpret JSON-based compound databases. It supports two major formats:

* Dictionary format where entries are stored as key-value pairs ({"1": {...}, "2": {...}}), typically extracted from curated datasets;

* List format where entries are stored as a list of compound dictionaries ([{"SMILES": "...", "Type": "..."}]).

## ⚙️ Core functionality
| Capability |	Description |
|------------ | ---------------------------------------------------------------------------------|
| JSON Database Loading	| Loads structured compound data from JSON (list or dict formats) |
| SMILES Querying	| Finds all compounds matching a given SMILES string |
| Phase Extraction	| Parses and returns numerical phase probability data as NumPy arrays |
| Phase Presence Detection |	Identifies compounds where a phase exists above a defined threshold |
| Type Classification	| Counts and categorizes compounds (anionic, cationic, etc.) |
| CSV & JSON Output	| Writes all query results, statistics, and summaries to structured outputs |
| Demo Mode	| Auto-generates a test database for demonstration or validation |
| Timestamped Outputs	| Optionally prevents overwriting by saving results in timestamped folders |

## 🚀 Quick Start

### 1️⃣ Installation

Clone the repository and install dependencies:


```
git clone https://github.com/ashkurti/DataExplorer.git
cd DataExplorer
pip install -r requirements.txt
```

Dependencies include:
numpy, pandas, and pytest (standard library).

### 2️⃣ Basic Usage

Run the tool on a JSON database to extract and summarize phase-state data:

```
python dataExplorer.py \
  --input my_database.json \
  --smiles "N=S(=O)(C)CCCCCCCCCCCC" \
  --phase "La" \
  --output ./outputs
```

This command will:

* Load my_database.json;

* Search for compounds with the given SMILES;

* Extract and analyze phase "La";

* Save results (CSV + JSON summary) in ./outputs.
  
### 3️⃣ Optional Flags

| Flag	| Description |
| --- | --- |
| --no_overwrite |	Save results in a timestamped subfolder (e.g. outputs/my_database_20251008_154501/) |
| --smiles |	SMILES string to search for (default: "all"), "all" if all smiles are to be included |
| --phase	| Phase label to analyze (default: "all"), "all" if all phases are to be included |
| --output | Base output directory (default: ./outputs) |

Example with timestamped output:

```
python dataExplorer.py --input data.json --smiles "C12CCCCC1C(=O)NC2=O" --phase "L1" --output ./outputs --no_overwrite
```

## 🧰 Demo Mode

You can test the tool without providing any input file.
Running the script without --input automatically generates a small example dataset:

```
python dataExplorer.py
```

This will create:

```
./demo_data/sample_db.json
```

and process it using default arguments generating the following structured output directory containing:

```
outputs/
└── sample_db/
    ├── matches_summary.csv     # SMILES-based matches
    ├── query_results.csv       # Compounds containing the target phase
    ├── type_counts.csv         # Ionic-type distribution summary
    ├── query_summary.json      # Metadata and file references
```

If --no_overwrite is used, timestamped directories are created automatically.

## 👩‍🔬 Data exploration examples

A ready-to-run shell script (*run_dataExplorer_examples.sh*) included with the codebase demonstrates several example use-cases of the data explorer tool.
It includes a variety of input combinations (default/demo mode, custom SMILES, different phases, and the --no_overwrite flag for timestamped runs).
You can try out any of these examples by copying them and typing them out separately in the command line within the same directory where the
*dataExplorer.py* tool is situated.

You can also try out all of these examples at once. To do so, first ensure that the
script (*run_dataExplorer_examples.sh*) is kept in the same directory as the data explorer *dataExplorer.py* tool.

Make such script executable:

```
chmod +x run_dataExplorer_examples.sh
```

Run it:

```
./run_dataExplorer_examples.sh
```

Each section of the script demonstrates:

* Default/demo behavior

* Searching by different SMILES

* Extracting different phase states (La, L1, etc.)

* Using --no_overwrite to create timestamped output subfolders

* Handling missing or unexpected phases.


## 🧪 Testing

A pytest-based test suite is included to validate core functionality. This is useful if
user intended to expand the codebase with including additional functionality for 
data exploration. If only intending to use the code as a data exploration tool rather
than expand it with additional functionality, please ignore this session.

Run all tests:

```
python3 -m pytest -v
```

Tests cover:

* Data loading and parsing;

* SMILES matching;

* Phase probability extraction;

* Type counting and output creation.


## 🧠 Design Principles

The codebase is designed with:

* Clarity and modularity as each function performs a single, testable task;

* Data safety as outputs can be timestamped to prevent loss;

* Extensibility as functions can be reused in notebooks or larger pipelines.

## 👩‍🔬 Example Applications

* Screening surfactant databases for lamellar or isotropic phase behavior;

* Preparing datasets for machine learning phase-prediction models;

* Generating clean summary statistics for literature review or publication;

* Automating routine analysis workflows in soft matter or formulation science.


## 🧾 License and Attribution

© 2025 UKRI STFC

Developed by Dr Ardita Shkurti as part of ongoing research into computational surfactant and phase behavior analysis.
Distributed for educational and research use.
