# ThermoCalc

**Thermodynamic process calculator** with a graphical user interface.

ThermoCalc solves ideal-gas state changes between two states and uses
[PYroMat](http://pyromat.org) for real temperature-dependent gas
properties. It shows the results in a Tkinter GUI and draws process
diagrams.

## Features

- Five processes: adiabatic, polytropic, isothermal, isobaric, isochoric
- Reversible and non-reversible adiabatic processes
- Any PYroMat ideal-gas species (for example `ig.air`, `ig.N2`, `ig.CO2`),
  with a searchable gas list
- Properties at both states: density, specific volume, R, molar mass,
  cp, cv, gamma, enthalpy, internal energy, entropy
- Mass from pV = mRT; changes in internal energy and enthalpy
  (average cp and cv of both states); work and heat from the first law
- Consistency check of the final state against the ideal-gas equation
- Diagrams: p-V, T-V, p-T and T-s, exportable as PNG, JPEG, PDF or SVG
- Results export to CSV
- Built-in help for the program, processes and gas selection


## Installation

### macOS and Linux

1. Install Python 3 and Tkinter.
   - macOS: installer from python.org (includes Tkinter).
     With Homebrew Python: `brew install python-tk`
   - Ubuntu/Debian/Mint: `sudo apt install python3 python3-venv python3-pip python3-tk git`
   - Fedora: `sudo dnf install python3-tkinter git`
   - Arch/Manjaro: `sudo pacman -S tk git`

2. Download the project and install dependencies:
   
git clone https://github.com/Laba-lab/ThermoCalc.git

cd ThermoCalc

python -m venv .venv

.venv\Scripts\activate

pip install -r requirements.txt

python ThermoCalc_v2.3.py

## Run

python3 ThermoCalc_v2.3.py



## How to use

1. Enter a PYroMat gas ID (for example `ig.N2`) and press
   **Load gas properties**.
2. Choose the process and reversibility. The field *n* is enabled only
   for polytropic and non-reversible adiabatic processes.
3. Enter p1, T1 and V1, plus **exactly one** final value (p2, T2 or V2).
   Units: **bar, K, cm3**.
4. Press **Calculate state values**.
5. Open a diagram or export the results with *File > Export results to CSV*.

Constrained processes fill the equal value automatically:

| Process    | Fixed value | Enter     |
|------------|-------------|-----------|
| Isobaric   | p2 = p1     | T2 or V2  |
| Isochoric  | V2 = V1     | p2 or T2  |
| Isothermal | T2 = T1     | p2 or V2  |

## Process exponents (p V^n = const)

| Process                 | n                          |
|-------------------------|----------------------------|
| Adiabatic, reversible   | gamma                      |
| Adiabatic, non-reversible | entered by user (n != gamma) |
| Polytropic              | entered by user            |
| Isothermal              | 1                          |
| Isobaric                | 0                          |
| Isochoric               | infinity                   |

## Notes and limitations

- Ideal-gas model only; no real-gas or phase-change behaviour.
- Energy changes use the average cp and cv of the two end states.
- Internal units are kPa, m3, K, kg and kJ.

## Author and license

Copyright (c) 2026 Josip Labetic.
Developed with the assistance of Perplexity AI.

See the `LICENSE` file for license terms.



