# 🧬 AI-powered Drug Similarity Predictor

A comprehensive command-line tool that identifies and compares structurally similar drugs using chemical fingerprints, machine learning, and molecular visualization.

## 🌟 Features

- **Molecular Fingerprinting**: Uses RDKit to generate Morgan fingerprints from SMILES strings
- **Similarity Analysis**: Implements Tanimoto coefficient and K-Nearest Neighbors algorithm
- **2D Structure Visualization**: Displays molecular structures using RDKit and Matplotlib
- **Comprehensive Drug Database**: Local CSV-based storage with detailed drug information
- **Interactive CLI**: User-friendly command-line interface with help and validation
- **Offline Operation**: Works completely offline without internet dependency

## 🔧 Requirements

- Python 3.9+
- RDKit (conda install -c conda-forge rdkit)
- Required Python packages (see requirements.txt)

## 📦 Installation

### Step 1: Clone or Download the Project
```bash
# Download all project files to your local directory
```

### Step 2: Install Dependencies

#### Option A: Using Conda (Recommended for RDKit)
```bash
# Create a new conda environment
conda create -n drug-predictor python=3.9
conda activate drug-predictor

# Install RDKit
conda install -c conda-forge rdkit

# Install other dependencies
pip install -r requirements.txt
```

#### Option B: Using pip (if RDKit is already available)
```bash
pip install -r requirements.txt
```

### Step 3: Verify Installation
```bash
python drug_cli.py --help
```

## 🚀 Usage

### Interactive Mode
```bash
python drug_cli.py
```

### Command Line Options
```bash
# Search for a specific drug
python drug_cli.py -q "Aspirin"

# Search using SMILES string
python drug_cli.py -q "CC(=O)OC1=CC=CC=C1C(=O)O"

# Skip molecular visualization
python drug_cli.py --no-viz

# List all available drugs
python drug_cli.py --list-drugs

# Show help
python drug_cli.py --help
```

### Interactive Commands
When running in interactive mode, you can use:
- `help` - Show available commands
- `list` - Display all drugs in database
- `quit` - Exit the application

## 📊 Example Workflows

### 1. Search by Drug Name
```
🔍 Enter Drug Name or SMILES: Aspirin

============================================================
🔍 DRUG INFORMATION
============================================================
Name: Aspirin
SMILES: CC(=O)OC1=CC=CC=C1C(=O)O
Composition: Acetylsalicylic acid
Usage: Pain relief and anti-inflammatory
Side Effects: Stomach irritation; bleeding
Alternatives: Ibuprofen; Acetaminophen
============================================================

🔬 SIMILAR DRUGS TO 'Aspirin'
============================================================
1. Ibuprofen
   Similarity Score: 0.234
   Usage: Non-steroidal anti-inflammatory drug (NSAID)
```

### 2. Search by SMILES String
```
🔍 Enter Drug Name or SMILES: CN1C=NC2=C1C(=O)N(C(=O)N2C)C

🧪 Processing SMILES: CN1C=NC2=C1C(=O)N(C(=O)N2C)C

🔬 SIMILAR DRUGS TO 'Input SMILES'
============================================================
1. Caffeine
   Similarity Score: 1.000
   Usage: Central nervous system stimulant
```

## 🗂️ Project Structure

```
drug-similarity-predictor/
├── src/
│   ├── __init__.py          # Package initialization
│   ├── cli.py               # Main CLI interface
│   ├── data_handler.py      # CSV data management
│   ├── similarity.py        # Molecular similarity engine
│   └── visualizer.py        # 2D structure visualization
├── data/
│   └── drugs.csv           # Drug database (20 common drugs)
├── drug_cli.py             # Main entry point
├── requirements.txt        # Python dependencies
└── README.md              # This file
```

## 🔬 Technical Details

### Molecular Fingerprinting
- **Algorithm**: Morgan fingerprints (ECFP) with radius=2
- **Size**: 1024-bit vectors
- **Library**: RDKit molecular toolkit

### Similarity Calculation
- **Metric**: Tanimoto coefficient (Jaccard similarity)
- **Range**: 0.0 (no similarity) to 1.0 (identical)
- **Algorithm**: K-Nearest Neighbors with Jaccard distance

### Database Schema
The CSV file contains the following columns:
- `DrugName`: Common name of the drug
- `SMILES`: Chemical structure representation
- `Composition`: Active pharmaceutical ingredient
- `Usage`: Medical applications
- `SideEffects`: Common adverse effects
- `Alternatives`: Alternative medications

## 🎨 Visualization Features

- **2D Molecular Structures**: Generated using RDKit's drawing capabilities
- **Grid Layout**: Multiple structures displayed in organized grids
- **Similarity Scores**: Visual indicators of structural similarity
- **High-Quality Output**: 300 DPI images suitable for reports

## 🛠️ Troubleshooting

### Common Issues

1. **RDKit Installation Error**
   ```bash
   # Use conda instead of pip for RDKit
   conda install -c conda-forge rdkit
   ```

2. **Missing CSV File**
   ```bash
   # Ensure drugs.csv is in the data/ directory
   ls data/drugs.csv
   ```

3. **Import Errors**
   ```bash
   # Verify all dependencies are installed
   pip install -r requirements.txt
   ```

4. **Visualization Not Working**
   - Install PIL: `pip install Pillow`
   - Ensure matplotlib backend is configured properly

### Performance Notes
- Initial fingerprint generation may take a few seconds
- Similarity calculations are optimized using scikit-learn
- Visualization requires GUI environment (may not work in headless servers)

## 📈 Extending the Database

To add more drugs to the database:

1. Edit `data/drugs.csv`
2. Add new rows with all required columns
3. Ensure SMILES strings are valid (use online SMILES validators)
4. Restart the application to reload data

Example new entry:
```csv
Metoprolol,CC(C)NCC(COC1=CC=C(C=C1)CC(=O)C)O,Metoprolol tartrate,Beta-blocker for hypertension,Fatigue; cold hands,Atenolol; Propranolol; Carvedilol
```

## 🤝 Contributing

To contribute to this project:

1. Fork the repository
2. Create a feature branch
3. Add new functionality or fix bugs
4. Ensure all tests pass
5. Submit a pull request

## 📄 License

This project is open-source and available under the MIT License.

## 🙏 Acknowledgments

- **RDKit**: Open-source cheminformatics toolkit
- **scikit-learn**: Machine learning library
- **matplotlib**: Plotting library for Python
- **pandas**: Data manipulation and analysis

## 📞 Support

For issues or questions:
1. Check the troubleshooting section
2. Ensure all dependencies are properly installed
3. Verify your Python environment meets the requirements

---

**Made with ❤️ for the chemistry and machine learning community**