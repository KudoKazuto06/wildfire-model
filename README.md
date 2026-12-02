# Stochastic Modeling of Wildfire Intensity Under Changing Environmental Conditions

STAT 471 — Probability I  
University of Alberta | Fall 2026

## Project Members

- Cong Thinh Nguyen

## Overview

This project investigates wildfire intensity under changing environmental
conditions using stochastic processes and Monte Carlo simulations.

Historical Alberta wildfire data (2006–2025) provides environmental reference
statistics and seasonal initial conditions. The stochastic trajectories are
synthetically generated using illustrative parameters.

## Project Structure

    stat471-wildfire-model/
    |-- data/                  # Historical and processed data
    |-- src/                   # Core simulation and analysis modules
    |-- experiments/           # Numerical experiments and plotting
    |-- results/               # Numerical results and figures
    |-- requirements.txt
    `-- README.md

## Core Modules

| File | Description |
|---|---|
| `src/config.py` | Model and simulation parameters |
| `src/environment.py` | Wind and humidity simulation |
| `src/intensity.py` | Wildfire intensity simulation |
| `src/simulation.py` | Coupled environmental and intensity simulation |
| `src/theoretical.py` | Analytical reference calculations |
| `src/monte_carlo.py` | Vectorized Monte Carlo simulation |
| `src/stopping_times.py` | Threshold crossing and first passage times |
| `src/sensitivity.py` | Parameter sensitivity analysis |
| `src/seasonal.py` | Seasonal environmental scenarios |
| `src/dependence.py` | Environmental dependence analysis |

## Installation

Requires Python 3 and the packages listed in `requirements.txt`.

Run from the project root directory:

    python -m venv .venv

Activate the environment on Windows:

    .venv\Scripts\Activate.ps1

On Linux or macOS:

    source .venv/bin/activate

Install dependencies:

    python -m pip install -r requirements.txt

## Running the Experiments

### Q1 — Coupled Stochastic System

    python -m experiments.baseline
    python -m experiments.validate_ou
    python -m experiments.wildfire_baseline

### Q2 — Terminal Intensity Distribution

    python -m experiments.intensity_distribution

### Q3 — Threshold Crossing

    python -m experiments.threshold_crossing

### Q4 — Parameter Sensitivity

    python -m experiments.sensitivity_analysis
    python -m experiments.plot_sensitivity

### Q5 — Seasonal Comparison

    python -m experiments.seasonal_comparison
    python -m experiments.plot_seasonal

### Q6 — Environmental Dependence

    python -m experiments.validate_dependence_engine
    python -m experiments.validate_correlated_ou
    python -m experiments.dependence_analysis
    python -m experiments.plot_dependence

## Results

- `results/figures/`: Generated visualization figures.
- `results/*.csv`: Numerical experiment summaries.
- `results/*.npz`: Saved simulation samples.

