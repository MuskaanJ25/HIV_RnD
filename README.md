# HIV_RnD
# Compartmental Models for HIV and Cervical Cancer (Spring 2025)

## Overview

This repository implements compartmental models for studying the dynamics of HIV and Cervical Cancer transmission and progression. The project focuses on parameter estimation and simulation using real-world epidemiological data from India, covering the period from 1991-2021.

The models implemented include:
- **SICR Model**: A four-compartment model tracking Susceptible (S), Infected (I), Cancer (C), and Recovered (R) populations
- **RANSAC-based Parameter Fitting**: Robust parameter estimation using RANSAC regression
- **Data Simulation**: Synthetic data generation with noise for model testing

This work serves as a foundation for understanding disease dynamics and evaluating intervention strategies.

---

## Repository Structure

```
HIV_RnD/
├── README.md                           # This file
├── requirements.txt                    # Python dependencies
│
├── R&D/                                # Main research and development directory
│   ├── Code/                           # Python scripts and Jupyter notebooks
│   │   ├── simulate_data.py            # Data simulation with noise generation
│   │   ├── sicr.py                     # SICR model parameter fitting
│   │   ├── ransac.py                   # RANSAC-based robust parameter fitting
│   │   ├── bleh.py                     # Incidence data processing utility
│   │   │
│   │   ├── sim.ipynb                   # HPVsim simulation notebook
│   │   ├── gen.ipynb                   # General analysis notebook
│   │   ├── bilinear.ipynb              # Bilinear model analysis
│   │   │
│   │   ├── population_data.csv         # Generated clean data
│   │   ├── noisy_population_data.csv   # Generated noisy data
│   │   └── hpvsim_india_1960_2023.csv  # HPV simulation output data
│   │
│   ├── Data/                           # Epidemiological datasets
│   │   ├── IHME-GBD_2021_DATA-a987d90f-1.csv    # Global Burden of Disease data
│   │   ├── Incidence_1991_2021_Copy.csv         # Annual incidence rates
│   │   └── Prevalence_1991_2021_Copy.csv        # Annual prevalence rates
│   │
│   ├── Papers/                         # Reference publications
│   │   ├── IDM_Screening_Paper_Arvinth-2.pdf
│   │   └── LSMR-SISC-2011.pdf
│   │
│   └── 22B1058_.pdf                    # Project document/report
```

---

## Model Description

### SICR Compartmental Model

The SICR model divides the population into four compartments with the following dynamics:

```
┌─────────────────────────────────────────────────────────────────┐
│                    SICR Model Flow Diagram                       │
├─────────────────────────────────────────────────────────────────┤
│                                                                 │
│   ┌──────────┐        α         ┌──────────┐        β          │
│   │          │ ─────────────▶   │          │ ─────────────▶   │
│   │  Susceptible│                │  Infected │                  │
│   │    (N)    │                  │    (I)   │                  │
│   │          │ ◀───────λ──────── │          │                  │
│   └──────────┘                  └────┬─────┘                  │
│         ▲                            │ γ                       │
│         │ λ                          │                         │
│         │                            ▼                         │
│   ┌─────┴─────┐              ┌──────────┐        ε           │
│   │           │ ◀─────────── │          │ ─────────────▶    │
│   │  Recovered │      δ      │  Cancer  │                     │
│   │    (R)    │ ◀─────────── │    (C)   │                     │
│   │           │              │          │                     │
│   └───────────┘              └────┬─────┘                     │
│                                     │ μ                       │
│                                     ▼                         │
│                                ┌─────────┐                    │
│                                │ Removed │                    │
│                                │  Deaths │                    │
│                                └─────────┘                    │
│                                                                 │
├─────────────────────────────────────────────────────────────────┤
│                                                                 │
│  Key Parameters:                                                │
│  ───────────────                                                │
│  • α (alpha): Transmission rate from Susceptible to Infected   │
│  • β (beta):  Progression rate from Infected to Cancer         │
│  • γ (gamma): Recovery rate from Infected                     │
│  • ε (epsilon): Recovery rate from Cancer                     │
│  • δ (delta): Relapse rate from Recovered to Susceptible       │
│  • λ (lambda): Natural death/National per-capita mortality      │
│  • μ (mu):    Cancer mortality rate                           │
│  • Λ (Lambda): Birth rate into susceptible population         │
│                                                                 │
└─────────────────────────────────────────────────────────────────┘
```

### Mathematical Equations

The system of differential equations governing the model:

```
dN/dt = Λ - (α + λ)N + δR
dI/dt = αN - (β + γ + λ)I
dC/dt = βI - (μ + ε + λ)C
dR/dt = εC + γI - (δ + λ)R
```

### Data Integration

- **N(t)**: Total female population (from global demographics data)
- **C(t)**: Cancer prevalence (from HPV incidence/prevalence datasets)
- **I(t)** and **R(t)**: Computed from N(t) and C(t) using algebraic constraints:
  ```
  R(t) = (9N + 24C) / 119
  I(t) = (10N - 13C) / 119
  ```

---

## Data Sources

### Epidemiological Data

The following datasets are included in the repository:

| File | Description | Source | Time Period |
|------|-------------|--------|-------------|
| `Incidence_1991_2021_Copy.csv` | Annual HPV incidence rates (15-49 years) | IHME-GBD 2021 | 1990-2020 |
| `Prevalence_1991_2021_Copy.csv` | Annual HPV prevalence rates (15-49 years) | IHME-GBD 2021 | 1990-2020 |
| `IHME-GBD_2021_DATA-a987d90f-1.csv` | Extended Global Burden of Disease data | IHME-GBD 2021 | Variable |
| `hpvsim_india_1960_2023.csv` | Simulated HPV dynamics for India | HPVsim model | 1960-2023 |

### Generated Data Files

| File | Description | Generated By |
|------|-------------|--------------|
| `population_data.csv` | Clean simulated population data | `simulate_data.py` |
| `noisy_population_data.csv` | Simulated data with Gaussian noise | `simulate_data.py` |

**Note:** Generated files are written to the `R&D/Code/` working directory when scripts are executed.

---

## Getting Started

### Prerequisites

- **Python**: Version 3.10 or higher (tested with Python 3.12.12)
- **pip**: Python package installer

### Setting Up a Virtual Environment (Recommended)

Using a virtual environment helps manage dependencies and prevents conflicts with system packages:

```bash
# Create a virtual environment
python -m venv venv

# Activate on Linux/macOS
source venv/bin/activate

# Activate on Windows
venv\Scripts\activate
```

### Installing Dependencies

#### Option 1: Install from requirements.txt (Recommended)

```bash
# Navigate to project root
cd HIV_RnD  # Or wherever this repository is located

# Install all dependencies
pip install -r requirements.txt
```

#### Option 2: Install packages manually

```bash
pip install numpy pandas scipy matplotlib scikit-learn jupyter
```

### Verify Installation

```bash
python -c "import numpy, pandas, scipy, matplotlib, sklearn; print('All dependencies installed successfully!')"
```

---

## How to Run

### Running Python Scripts

Navigate to the code directory before running scripts (**important**: the directory name contains `&`, so use quotes):

```bash
# Navigate to the Code directory
cd "R&D/Code"

# Run the SICR parameter fitting script
python sicr.py

# Run the RANSAC robust fitting script
python ransac.py

# Run the data simulation script
python simulate_data.py
```

### Expected Output

#### `sicr.py` Output:
```
Fitted parameters:
Alpha: <value>
Beta: <value>
Gamma: <value>
Delta: 0.3500
Epsilon: 0.1034
Mu: 0.1087
Lam (hardcoded): 0.0142
```

#### `ransac.py` Output:
```
Fitted parameters using RANSAC:
Alpha: <value>
Beta: <value>
Gamma: <value>
Delta: 0.3500
Epsilon: 0.1034
Mu: 0.1087
Lam (hardcoded): 0.0142
Number of inliers: <N> out of 31
```

#### `simulate_data.py` Output:
- Generates and saves `population_data.csv`
- Generates and saves `noisy_population_data.csv`
- Displays a matplotlib plot showing population dynamics over 10 years

---

## Jupyter Notebooks

### Available Notebooks

| Notebook | Purpose |
|----------|---------|
| `sim.ipynb` | HPV simulation using HPVsim package |
| `gen.ipynb` | General exploratory analysis |
| `bilinear.ipynb` | Bilinear model implementation |

### How to Run Notebooks

```bash
# Navigate to the Code directory
cd "R&D/Code"

# Start Jupyter Notebook
jupyter notebook

# Alternatively, start JupyterLab if installed
jupyter lab
```

Then navigate and open the desired notebook in the browser interface.

**Note:** The HPVsim package will download required data files automatically on first run. This may take a few moments.

---

## Dependencies

### Core Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| `numpy` | >=1.20.0 | Numerical computations |
| `pandas` | >=1.3.0 | Data manipulation and CSV handling |
| `scipy` | >=1.7.0 | Optimization and least squares fitting |
| `matplotlib` | >=3.3.0 | Plotting and visualization |
| `scikit-learn` | >=1.0.0 | RANSAC regression |

### Optional Dependencies

| Package | Purpose |
|---------|---------|
| `jupyter` | Interactive notebook environment |
| `hpvsim` | HPV-specific modeling (for notebooks) |

### Full requirements.txt

The `requirements.txt` file included in the repository contains:

```
numpy>=1.20.0
pandas>=1.3.0
scipy>=1.7.0
matplotlib>=3.3.0
scikit-learn>=1.0.0
jupyter>=1.0.0
```

---

## Troubleshooting

### Common Issues

#### Issue: `ModuleNotFoundError: No module named 'numpy'`

**Cause:** Dependencies are not installed or virtual environment is not activated.

**Solution:**
```bash
# Make sure virtual environment is activated
source venv/bin/activate  # On Linux/macOS
# OR
venv\Scripts\activate     # On Windows

# Install dependencies
pip install -r requirements.txt
```

#### Issue: Paths containing `&` character in shell commands

**Cause:** The directory name `R&D` contains the special character `&`, which can be interpreted as a shell operator.

**Solution:** Always quote the path:
```bash
cd "R&D/Code"        # Correct
cd R&D/Code          # May fail or have unexpected behavior
```

#### Issue: Permission denied when writing CSV files

**Cause:** The script tries to write to a directory without write permissions.

**Solution:** Ensure you have write permissions in the `R&D/Code/` directory, or run from a directory where you have write access.

#### Issue: Plot windows not appearing

**Cause:** Matplotlib backend issues in remote or headless environments.

**Solution:** Modify the code to save plots instead of displaying them:
```python
# For remote/SSH environments, use:
import matplotlib
matplotlib.use('Agg')
```

---

## Script Details

### `simulate_data.py`

**Purpose:** Generates synthetic population data following SICR dynamics with configurable parameters and adds Gaussian noise for robustness testing.

**Key Features:**
- Simulates 10 years (300 months) of population dynamics
- Generates clean and noisy datasets
- Displays population trajectory plots
- Parameters: α, β, γ, δ, ε, μ, λ, Λ

**Usage:**
```bash
cd "R&D/Code"
python simulate_data.py
```

**Outputs:**
- `population_data.csv` - Clean simulation output
- `noisy_population_data.csv` - Output with Gaussian noise
- Matplotlib figure showing N, I, C, R over time

---

### `sicr.py`

**Purpose:** Fits SICR model parameters to real-world epidemiological data using scipy's least squares optimization.

**Key Features:**
- Uses historical data from 1991-2021
- Fits α, β, γ while keeping δ, ε, μ, λ fixed
- Implements residual-based optimization
- Bounds-constrained parameter estimation

**Usage:**
```bash
cd "R&D/Code"
python sicr.py
```

**Output:** Displays fitted parameter values in the console.

---

### `ransac.py`

**Purpose:** Performs robust parameter estimation using RANSAC (RANdom SAmple Consensus) regression to handle outliers in the data.

**Key Features:**
- Uses sklearn's RANSACRegressor with Lasso estimator
- Enforces positive parameter constraints
- Identifies inliers vs outliers
- More robust to data anomalies than standard least squares

**Usage:**
```bash
cd "R&D/Code"
python ransac.py
```

**Output:** Displays fitted parameters and the count of inliers.

---

### `bleh.py`

**Purpose:** Utility script for processing and aggregating incidence data by year.

**Key Features:**
- Sums incidence values grouped by years
- Data preprocessing helper

---

## Model Parameters

### Parameter Definitions and Typical Values

| Symbol | Name | Description | Typical Range |
|--------|------|-------------|---------------|
| α | alpha | Infection transmission rate | 0.005 - 0.04 |
| β | beta | Progression to cancer rate | 0.001 - 0.01 |
| γ | gamma | Recovery rate (infected) | 0.1 - 0.5 |
| ε | epsilon | Recovery rate (cancer) | 0.05 - 0.15 |
| δ | delta | Relapse/reinfection rate | 0.2 - 0.4 |
| λ | lambda | Natural per-capita death rate | 0.01 - 0.02 |
| μ | mu | Cancer mortality rate | 0.08 - 0.12 |
| Λ | Lambda | Birth/immigration rate | 0.1 - 0.2 |

### Hardcoded Values

In the current implementation, the following parameters are held constant during fitting:
- λ = 0.014178 (per 1,000 female adults)
- δ = 0.35
- ε = 0.1034
- μ = 0.108696

These can be modified in the source code to explore different scenarios.

---

## Reproducibility

This repository is structured to enable reproducible research:

1. **Version Control**: All code is version-controlled
2. **Fixed Random Seeds**: RANSAC uses `random_state=42` for reproducibility
3. **Documented Parameters**: All model parameters are explicitly specified
4. **Standard Dependencies**: requirements.txt specifies package versions

To reproduce results:

```bash
# Clone repository
cd HIV_RnD

# Create virtual environment
python -m venv venv
source venv/bin/activate

# Install dependencies
pip install -r requirements.txt

# Run scripts
cd "R&D/Code"
python sicr.py
python ransac.py
python simulate_data.py
```

---

## Citation and References

### Key Publications

1. **IDM Screening Paper** - Cervical cancer screening strategies
   - File: `R&D/Papers/IDM_Screening_Paper_Arvinth-2.pdf`

2. **LSMR-SISC-2011** - Mathematical and statistical methods in epidemiology
   - File: `R&D/Papers/LSMR-SISC-2011.pdf`

### Data Sources

- **IHME GBD 2021**: Institute for Health Metrics and Evaluation, Global Burden of Disease Study 2021
- **HPVsim**: HPV modeling framework by IDM (Institute for Disease Modeling)

### How to Cite

If you use this code or reference this work, please cite:

```
[Author Names]. (2025). Compartmental Models for HIV and Cervical Cancer.
GitHub Repository. https://github.com/[username]/HIV_RnD
```

---

## Disclaimer

This software is provided for research and educational purposes only. The models and simulations are simplified representations of complex epidemiological processes and should not be used for clinical decision-making or public health policy without validation from domain experts.

**The authors and contributors disclaim all liability for any use of this code for real-world medical or public health decisions.**

---

## License

This repository is part of an academic research project. Please contact the maintainers for information on licensing and usage terms.

---

## Contributing

This project is currently under active development for Spring 2025 coursework.

### Future Roadmap

- [ ] Add comprehensive unit tests
- [ ] Implement model validation metrics
- [ ] Add CLI interface for parameter exploration
- [ ] Include more visualizations and dashboards
- [ ] Document model assumptions and limitations in detail
- [ ] Package as installable library
- [ ] Add Dockerfile for containerized deployment

### Submitting Issues

If you encounter bugs or have questions:
1. Check this README for common solutions
2. Review existing issues (if tracking is set up)
3. Provide Python version, OS, and error messages in bug reports

---

## Contact

For questions related to this project, please contact the research team at:

- **Course**: [Course Name/Number]
- **Semester**: Spring 2025
- **Institution**: [Institution Name]

---

## Acknowledgments

- Institute for Health Metrics and Evaluation (IHME) for GBD data
- Institute for Disease Modeling (IDM) for HPVsim framework
- SciPy and scikit-learn communities for optimization tools
- Open-source Python scientific computing ecosystem

---

## Quick Reference

```bash
# Setup
python -m venv venv
source venv/bin/activate
pip install -r requirements.txt

# Run scripts
cd "R&D/Code"
python simulate_data.py    # Generate synthetic data
python sicr.py            # Fit SICR parameters
python ransac.py          # Robust RANSAC fitting

# Run notebooks
jupyter notebook
```

---

**Last Updated:** Spring 2025
**Python Version:** 3.12.12
**Status:** Development