"""
ThermoCalc - Thermodynamic process calculator.

Author: Josip Labetic
Copyright (c) 2026 Josip Labetic
Developed with the assistance of Perplexity AI.

Ideal-gas state-change calculator with PYroMat gas properties.

Internal calculation units:
    Pressure: kPa
    Volume:   m3
    Temperature: K
    Mass:     kg
    Energy:   kJ

GUI input units:
    Pressure: bar
    Volume:   cm3
    Temperature: K
"""

import contextlib
import csv
import io
import math
import sys
from datetime import datetime

import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np
import pyromat as pm

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import (
    FigureCanvasTkAgg,
    NavigationToolbar2Tk,
)
from matplotlib.patches import FancyArrowPatch


# ---------------------------------------------------------------------------
# Application identity and credits
# ---------------------------------------------------------------------------

APP_NAME = "ThermoCalc"
APP_SUBTITLE = "Thermodynamic process calculator"
APP_VERSION = "2.4"
APP_AUTHOR = "Josip Labetic"
APP_YEAR = "2026"
APP_CREDITS = "Developed with the assistance of Perplexity AI"

# Single-line copyright notice used in About, diagrams and CSV files.
# \u00a9 is the copyright sign.
APP_COPYRIGHT = f"\u00a9 {APP_YEAR} {APP_AUTHOR}"

# Text printed at the bottom of every diagram image.
DIAGRAM_SIGNATURE = (
    f"{APP_NAME} v{APP_VERSION}  |  {APP_COPYRIGHT}  |  {APP_CREDITS}"
)


def set_macos_app_name(name):
    """
    Replace "Python" in the macOS menu bar with the program name.
    Needs: pip install pyobjc-framework-Cocoa
    Must run BEFORE the Tk window is created.
    Does nothing on Windows and Linux.
    """

    if sys.platform != "darwin":
        return

    try:
        from Foundation import NSBundle

        bundle = NSBundle.mainBundle()

        if bundle:
            info = (
                bundle.localizedInfoDictionary()
                or bundle.infoDictionary()
            )

            if info and info["CFBundleName"] == "Python":
                info["CFBundleName"] = name

    except Exception:
        # pyobjc not installed: the menu simply keeps the name "Python"
        pass


# ---------------------------------------------------------------------------
# PYroMat unit configuration
# ---------------------------------------------------------------------------

pm.config["unit_pressure"] = "kPa"
pm.config["unit_energy"] = "kJ"
pm.config["unit_temperature"] = "K"
pm.config["unit_mass"] = "kg"
pm.config["unit_volume"] = "m3"


# ---------------------------------------------------------------------------
# Process definitions
# ---------------------------------------------------------------------------

PROCESSES = [
    "Adiabatic",
    "Polytropic",
    "Isothermal",
    "Isobaric",
    "Isochoric",
]

REVERSIBILITY_OPTIONS = [
    "Reversible",
    "Non-reversible",
]

COMMON_GASES = [
    "ig.air",
    "ig.N2",
    "ig.O2",
    "ig.H2",
    "ig.He",
    "ig.CO2",
    "ig.CH4",
    "ig.C3H8",
    "ig.H2O",
]

# Common gases shown first in the gas list and used as a fallback if the
# PYroMat table cannot be read. Columns: ID, formula, name.
COMMON_GAS_TABLE = [
    ("ig.air", "Air", "Air (mixture)"),
    ("ig.N2", "N2", "Nitrogen"),
    ("ig.O2", "O2", "Oxygen"),
    ("ig.H2", "H2", "Hydrogen"),
    ("ig.He", "He", "Helium"),
    ("ig.Ar", "Ar", "Argon"),
    ("ig.Ne", "Ne", "Neon"),
    ("ig.CO2", "CO2", "Carbon dioxide"),
    ("ig.CO", "CO", "Carbon monoxide"),
    ("ig.CH4", "CH4", "Methane"),
    ("ig.C2H6", "C2H6", "Ethane"),
    ("ig.C3H8", "C3H8", "Propane"),
    ("ig.H2O", "H2O", "Water vapor"),
    ("ig.NH3", "NH3", "Ammonia"),
    ("ig.N2O", "N2O", "Nitrous oxide"),
    ("ig.H2S", "H2S", "Hydrogen sulfide"),
]


# ---------------------------------------------------------------------------
# Help texts
# ---------------------------------------------------------------------------

HELP_TEXT = """HOW TO USE THE PROGRAM

1. Choose a gas
   Type a PYroMat gas ID (for example ig.N2) or pick one from the
   list, then press "Load gas properties".
   The full list is under Gas > Gas names.

2. Choose the process and reversibility.
   The n field is only enabled when you must provide n
   (Polytropic, or Adiabatic + Non-reversible).

3. Enter the known values
   Always enter p1, T1 and V1, plus exactly ONE final value
   (p2, T2 or V2). Units: bar, K, cm3.
   Constrained processes fill in the equal value automatically:
     Isobaric   : p2 = p1  -> enter T2 or V2
     Isochoric  : V2 = V1  -> enter p2 or T2
     Isothermal : T2 = T1  -> enter p2 or V2

4. Press "Calculate state values".

   After "Load gas properties" the simplified p-V and T-s diagrams of
   the selected process appear under "Process visualization". They follow
   the process, the reversibility and the exponent n, and use the gamma
   of the loaded gas.

5. Open a diagram (p-V, T-V, p-T, T-s). In the diagram window you can
   save the diagram as an image (PNG, JPEG, PDF, SVG).
   Export the numerical results with File > Export results to CSV.

NOTES
 - Energy changes use average cp and cv of both states.
 - Mass is calculated from p1, V1, T1 with pV = mRT.
"""

PROCESS_HELP_TEXT = """PROCESS EXPONENTS (p V^n = constant)

Adiabatic, reversible   n = gamma, Q = 0, ds = 0
Adiabatic, non-reversible  n entered by the user (n != gamma),
                        Q = 0, ds > 0
Polytropic              n entered by the user
Isothermal              n = 1
Isobaric                n = 0
Isochoric               n = infinity

WORK
 General (n != 1):  W = (p2 V2 - p1 V1) / (1 - n)
 Isothermal:        W = p1 V1 ln(V2 / V1)
 Isobaric:          W = p (V2 - V1)
 Isochoric:         W = 0

FIRST LAW
 Q = dU + W
"""

GAS_HELP_TEXT = """HOW TO ENTER A GAS

A gas is identified by its PYroMat ID: the prefix "ig." followed by
the chemical formula, for example:

   ig.O2    oxygen
   ig.N2    nitrogen
   ig.CO2   carbon dioxide
   ig.air   air

Two ways to select a gas:
 1. Type the ID in the gas field and press "Load gas properties".
 2. Open Gas > Gas names, search for the gas, select it and press
    "Use selected gas" (or double-click it).

The ID is case-sensitive. Use "ig.CO2", not "ig.co2".
"""


# ---------------------------------------------------------------------------
# PYroMat property functions
# ---------------------------------------------------------------------------

def get_gas_object(gas_id):
    """Load any gas available in PYroMat using its gas ID."""

    try:
        gas = pm.get(gas_id)
    except Exception as error:
        raise ValueError(
            f"Cannot load PYroMat gas '{gas_id}'.\n"
            f"Check the gas ID and PYroMat installation.\n\n{error}"
        )

    return gas


def call_pyromat_property(gas, method_name, **kwargs):
    """Call a PYroMat property method and return a float."""

    if not hasattr(gas, method_name):
        raise AttributeError(
            f"The selected PYroMat gas object has no method "
            f"'{method_name}'."
        )

    method = getattr(gas, method_name)

    result = method(**kwargs)

    return float(np.atleast_1d(result)[0])


def get_density(gas, temperature, pressure):
    """Get density using rho() or d(), depending on the PYroMat model."""

    if hasattr(gas, "rho"):
        return call_pyromat_property(
            gas,
            "rho",
            T=temperature,
            p=pressure,
        )

    elif hasattr(gas, "d"):
        return call_pyromat_property(
            gas,
            "d",
            T=temperature,
            p=pressure,
        )

    else:
        raise AttributeError(
            "The selected PYroMat gas object does not provide a "
            "supported density method."
        )


def get_state_properties(gas, temperature, pressure):
    """
    Calculate gas properties at one thermodynamic state.

    Inputs:
        gas        : PYroMat gas object
        temperature: K
        pressure   : kPa
    """

    if temperature is None or pressure is None:
        raise ValueError(
            "Temperature and pressure are required to calculate "
            "gas properties."
        )

    temperature = float(temperature)
    pressure = float(pressure)

    if temperature <= 0:
        raise ValueError("Temperature must be greater than zero.")

    if pressure <= 0:
        raise ValueError("Pressure must be greater than zero.")

    density = get_density(gas, temperature, pressure)

    specific_volume = 1.0 / density

    R = call_pyromat_property(gas, "R")
    mw = call_pyromat_property(gas, "mw")

    cp = call_pyromat_property(
        gas,
        "cp",
        T=temperature,
    )

    cv = call_pyromat_property(
        gas,
        "cv",
        T=temperature,
    )

    gamma = cp / cv

    enthalpy = call_pyromat_property(
        gas,
        "h",
        T=temperature,
    )

    if hasattr(gas, "e"):
        internal_energy = call_pyromat_property(
            gas,
            "e",
            T=temperature,
        )

    elif hasattr(gas, "u"):
        internal_energy = call_pyromat_property(
            gas,
            "u",
            T=temperature,
        )

    else:
        internal_energy = enthalpy - R * temperature

    entropy = call_pyromat_property(
        gas,
        "s",
        T=temperature,
        p=pressure,
    )

    return {
        "T": temperature,
        "p": pressure,
        "rho": density,
        "v": specific_volume,
        "R": R,
        "mw": mw,
        "cp": cp,
        "cv": cv,
        "gamma": gamma,
        "h": enthalpy,
        "u": internal_energy,
        "s": entropy,
    }


# ---------------------------------------------------------------------------
# Calculation functions
# ---------------------------------------------------------------------------

def parse_optional_float(value):
    """Convert an Entry text value to float, or return None if empty."""

    value = value.strip()

    if value == "":
        return None

    try:
        return float(value)
    except ValueError:
        raise ValueError(f"Invalid numeric value: '{value}'")


def validate_positive(value, name):
    """Ensure that a thermodynamic value is positive."""

    if value is not None and value <= 0:
        raise ValueError(f"{name} must be greater than zero.")


def calculate_mass(p_kpa, V_m3, T_k, R):
    """Calculate mass using pV = mRT."""

    if p_kpa is None or V_m3 is None or T_k is None:
        raise ValueError(
            "p1, T1, and V1 must be known to calculate mass."
        )

    return p_kpa * V_m3 / (R * T_k)


def get_theoretical_exponent(process_name, gamma):
    """Return the theoretical polytropic exponent for a process."""

    if process_name == "Adiabatic":
        return gamma

    elif process_name == "Isothermal":
        return 1.0

    elif process_name == "Isobaric":
        return 0.0

    elif process_name == "Isochoric":
        return math.inf

    else:
        return None


_gas_table_cache = None


def load_pyromat_gas_table():
    """
    Read every ideal-gas species from PYroMat.

    pm.info() prints a table to stdout, so the output is captured and
    parsed. Returns rows: (id, class, molar mass, CAS, name).
    The result is cached because the table is large.
    """

    global _gas_table_cache

    if _gas_table_cache is not None:
        return _gas_table_cache

    buffer = io.StringIO()

    with contextlib.redirect_stdout(buffer):
        pm.info()

    rows = []

    for line in buffer.getvalue().splitlines():
        parts = [part.strip() for part in line.split(" : ")]

        # Only ideal-gas species lines start with "ig."
        if len(parts) < 3 or not parts[0].startswith("ig."):
            continue

        if len(parts) >= 5:
            # Newer format: ID : class : MW : CAS : name
            rows.append(
                (parts[0], parts[1], parts[2], parts[3], parts[4])
            )
        else:
            # Older format: ID : class : name : properties
            rows.append(
                (parts[0], parts[1], "", "", parts[2].lstrip(": "))
            )

    _gas_table_cache = rows

    return rows


def solve_process(
    process_name,
    reversibility,
    p1,
    T1,
    V1,
    p2,
    T2,
    V2,
    gas,
    gas_id,
    n_input,
):
    """
    Solve an ideal-gas process between state 1 and state 2.

    Required inputs:
        p1, T1, V1
        plus exactly one of p2, T2, V2

    For isochoric, isothermal, and isobaric processes, the equal
    property is automatically recognized.

    n_input is only used for Polytropic and Non-reversible Adiabatic
    processes. The GUI disables and clears the n field in all other
    cases, so n_input is None there.
    """

    for value, name in [
        (p1, "p1"),
        (p2, "p2"),
        (T1, "T1"),
        (T2, "T2"),
        (V1, "V1"),
        (V2, "V2"),
    ]:
        validate_positive(value, name)

    # Automatic equality for constrained processes

    if process_name == "Isochoric":

        if V1 is None and V2 is not None:
            V1 = V2

        elif V2 is None and V1 is not None:
            V2 = V1

        elif V1 is not None and V2 is not None:
            if not math.isclose(V1, V2, rel_tol=1e-9):
                raise ValueError(
                    "For an isochoric process, V1 and V2 must be equal."
                )

    elif process_name == "Isothermal":

        if T1 is None and T2 is not None:
            T1 = T2

        elif T2 is None and T1 is not None:
            T2 = T1

        elif T1 is not None and T2 is not None:
            if not math.isclose(T1, T2, rel_tol=1e-9):
                raise ValueError(
                    "For an isothermal process, T1 and T2 must be equal."
                )

    elif process_name == "Isobaric":

        if p1 is None and p2 is not None:
            p1 = p2

        elif p2 is None and p1 is not None:
            p2 = p1

        elif p1 is not None and p2 is not None:
            if not math.isclose(p1, p2, rel_tol=1e-9):
                raise ValueError(
                    "For an isobaric process, p1 and p2 must be equal."
                )

    # Initial state must be fully defined

    if p1 is None or T1 is None or V1 is None:
        raise ValueError(
            "The initial state is not fully defined. "
            "Enter enough values so that p1, T1, and V1 can be determined."
        )

    # Determine required final-state input

    if process_name == "Isochoric":
        final_known = [
            value for value in [p2, T2] if value is not None
        ]

    elif process_name == "Isothermal":
        final_known = [
            value for value in [p2, V2] if value is not None
        ]

    elif process_name == "Isobaric":
        final_known = [
            value for value in [T2, V2] if value is not None
        ]

    else:
        final_known = [
            value for value in [p2, T2, V2] if value is not None
        ]

    if len(final_known) != 1:
        if process_name == "Isochoric":
            message = (
                "For an isochoric process, enter exactly one of "
                "p2 or T2. V2 is automatically equal to V1."
            )

        elif process_name == "Isothermal":
            message = (
                "For an isothermal process, enter exactly one of "
                "p2 or V2. T2 is automatically equal to T1."
            )

        elif process_name == "Isobaric":
            message = (
                "For an isobaric process, enter exactly one of "
                "T2 or V2. p2 is automatically equal to p1."
            )

        else:
            message = (
                "Enter exactly one final-state value: "
                "p2, T2, or V2."
            )

        raise ValueError(message)

    # Determine process exponent

    properties_1 = get_state_properties(gas, T1, p1)

    gamma_1 = properties_1["gamma"]

    if process_name == "Adiabatic":

        if reversibility == "Reversible":
            # Isentropic path: n equals gamma at state 1
            n = gamma_1

        elif reversibility == "Non-reversible":
            # The path is not isentropic, so the user must supply n
            if n_input is None:
                raise ValueError(
                    "For a non-reversible adiabatic process, enter a "
                    "polytropic exponent n different from gamma."
                )

            if n_input <= 0:
                raise ValueError(
                    "Polytropic exponent n must be greater than zero."
                )

            if math.isclose(n_input, gamma_1, rel_tol=1e-9):
                raise ValueError(
                    "For a non-reversible adiabatic process, n must be "
                    "different from gamma."
                )

            n = n_input

        else:
            raise ValueError(
                "Select either Reversible or Non-reversible."
            )

    elif process_name == "Polytropic":

        if n_input is None:
            raise ValueError("Enter the polytropic exponent n.")

        if n_input <= 0:
            raise ValueError(
                "Polytropic exponent n must be greater than zero."
            )

        n = n_input

    elif process_name == "Isothermal":
        n = 1.0

    elif process_name == "Isobaric":
        n = 0.0

    elif process_name == "Isochoric":
        n = math.inf

    else:
        raise ValueError(f"Unknown process: {process_name}")

    R = properties_1["R"]

    m = calculate_mass(p1, V1, T1, R)

    # Calculate final state

    if process_name == "Isobaric":

        p2 = p1

        if T2 is not None and V2 is None:
            V2 = V1 * T2 / T1

        elif V2 is not None and T2 is None:
            T2 = T1 * V2 / V1

    elif process_name == "Isochoric":

        V2 = V1

        if T2 is not None and p2 is None:
            p2 = p1 * T2 / T1

        elif p2 is not None and T2 is None:
            T2 = T1 * p2 / p1

    elif process_name == "Isothermal":

        T2 = T1

        if V2 is not None and p2 is None:
            p2 = p1 * V1 / V2

        elif p2 is not None and V2 is None:
            V2 = p1 * V1 / p2

    else:
        # Adiabatic or polytropic process

        if V2 is not None:
            p2 = p1 * (V1 / V2) ** n
            T2 = T1 * (V1 / V2) ** (n - 1.0)

        elif p2 is not None:
            V2 = V1 * (p1 / p2) ** (1.0 / n)
            T2 = T1 * (p2 / p1) ** ((n - 1.0) / n)

        elif T2 is not None:
            V2 = V1 * (T1 / T2) ** (1.0 / (n - 1.0))
            p2 = p1 * (V1 / V2) ** n

    for value, name in [
        (p2, "p2"),
        (T2, "T2"),
        (V2, "V2"),
    ]:
        validate_positive(value, name)

    T2_ideal_gas = p2 * V2 / (m * R)

    if not math.isclose(T2, T2_ideal_gas, rel_tol=1e-6):
        raise ValueError(
            "The entered values are not consistent with the ideal-gas "
            "equation and the selected process."
        )

    # PYroMat properties at both states

    properties_2 = get_state_properties(gas, T2, p2)

    cp_average = 0.5 * (
        properties_1["cp"] + properties_2["cp"]
    )

    cv_average = 0.5 * (
        properties_1["cv"] + properties_2["cv"]
    )

    delta_u = m * cv_average * (T2 - T1)
    delta_h = m * cp_average * (T2 - T1)

    if process_name == "Isochoric":
        W = 0.0

    elif process_name == "Isobaric":
        W = p1 * (V2 - V1)

    elif process_name == "Isothermal":
        W = p1 * V1 * math.log(V2 / V1)

    else:
        W = (p2 * V2 - p1 * V1) / (1.0 - n)

    if process_name == "Adiabatic":
        Q = 0.0
    else:
        Q = delta_u + W

    if process_name == "Adiabatic" and reversibility == "Reversible":
        delta_s = 0.0
    else:
        delta_s = properties_2["s"] - properties_1["s"]

    entropy_generation = (
        delta_s if process_name == "Adiabatic" else None
    )

    return {
        "process": process_name,
        "reversibility": reversibility,
        "gas_id": gas_id,
        "p1": p1,
        "p2": p2,
        "T1": T1,
        "T2": T2,
        "V1": V1,
        "V2": V2,
        "m": m,
        "n": n,
        "gamma_1": properties_1["gamma"],
        "gamma_2": properties_2["gamma"],
        "properties_1": properties_1,
        "properties_2": properties_2,
        "cp_average": cp_average,
        "cv_average": cv_average,
        "W": W,
        "Q": Q,
        "delta_u": delta_u,
        "delta_h": delta_h,
        "delta_s": delta_s,
        "entropy_generation": entropy_generation,
    }


def generate_process_data(result, number_of_points=300):
    """Generate intermediate values for process plots."""

    process_name = result["process"]
    reversibility = result["reversibility"]

    p1 = result["p1"]
    T1 = result["T1"]
    V1 = result["V1"]
    m = result["m"]
    n = result["n"]

    R = result["properties_1"]["R"]
    cv_average = result["cv_average"]

    V_values = np.linspace(V1, result["V2"], number_of_points)

    if process_name == "Isobaric":
        p_values = np.full_like(V_values, p1)
        T_values = p_values * V_values / (m * R)

    elif process_name == "Isochoric":
        V_values = np.full_like(V_values, V1)
        p_values = np.linspace(p1, result["p2"], number_of_points)
        T_values = p_values * V_values / (m * R)

    else:
        p_values = p1 * (V1 / V_values) ** n
        T_values = p_values * V_values / (m * R)

    if process_name == "Adiabatic" and reversibility == "Reversible":
        s_values = np.full_like(T_values, 0.0)

    else:
        s_values = (
            cv_average * np.log(T_values / T1)
            + R * np.log(V_values / V1)
        )

    return V_values, p_values, T_values, s_values


def build_csv_rows(result):
    """
    Convert a solve_process() result into CSV rows.

    Each row: (section, quantity, unit, value).
    The first rows identify the program, the author and the export time.
    Pressure is exported in bar and volume in cm3 to match the GUI.
    """

    p1 = result["properties_1"]
    p2 = result["properties_2"]

    rows = [
        ("Program", "Name", "", f"{APP_NAME} - {APP_SUBTITLE}"),
        ("Program", "Version", "", APP_VERSION),
        ("Program", "Author", "", APP_AUTHOR),
        ("Program", "Copyright", "", APP_COPYRIGHT),
        ("Program", "Credits", "", APP_CREDITS),
        (
            "Program",
            "Exported",
            "",
            f"{datetime.now():%Y-%m-%d %H:%M:%S}",
        ),
        ("General", "Gas ID", "", result["gas_id"]),
        ("General", "Process", "", result["process"]),
        ("General", "Reversibility", "", result["reversibility"]),
        ("General", "Polytropic exponent n", "-", result["n"]),
        ("General", "Mass m", "kg", result["m"]),
    ]

    for number, props, V in [
        (1, p1, result["V1"]),
        (2, p2, result["V2"]),
    ]:
        section = f"State {number}"

        rows.extend([
            (section, "Pressure", "bar", props["p"] / 100.0),
            (section, "Temperature", "K", props["T"]),
            (section, "Volume", "cm3", V * 1.0e6),
            (section, "Density", "kg/m3", props["rho"]),
            (section, "Specific volume", "m3/kg", props["v"]),
            (section, "Gas constant R", "kJ/(kg K)", props["R"]),
            (section, "Molar mass M", "kg/kmol", props["mw"]),
            (section, "cp", "kJ/(kg K)", props["cp"]),
            (section, "cv", "kJ/(kg K)", props["cv"]),
            (section, "Gamma", "-", props["gamma"]),
            (section, "Enthalpy h", "kJ/kg", props["h"]),
            (section, "Internal energy u", "kJ/kg", props["u"]),
            (section, "Entropy s", "kJ/(kg K)", props["s"]),
        ])

    rows.extend([
        ("Energy", "Work W", "kJ", result["W"]),
        ("Energy", "Heat Q", "kJ", result["Q"]),
        ("Energy", "Internal energy change dU", "kJ", result["delta_u"]),
        ("Energy", "Enthalpy change dH", "kJ", result["delta_h"]),
        ("Energy", "Entropy change ds", "kJ/(kg K)", result["delta_s"]),
    ])

    return rows


# ---------------------------------------------------------------------------
# Gas names window
# ---------------------------------------------------------------------------

class GasNamesWindow(tk.Toplevel):
    """Searchable list of all ideal gases available in PYroMat."""

    def __init__(self, parent, on_select):
        super().__init__(parent)

        self.title("Gas names")
        self.geometry("900x560")
        self.minsize(700, 400)

        # Callback that receives the chosen gas ID
        self.on_select = on_select

        self.common_only_var = tk.BooleanVar(value=True)
        self.search_var = tk.StringVar()

        self.create_widgets()
        self.load_rows()
        self.refresh_table()

        # Re-filter whenever the search text or the checkbox changes
        self.search_var.trace_add("write", lambda *a: self.refresh_table())
        self.common_only_var.trace_add(
            "write", lambda *a: self.refresh_table()
        )

    def create_widgets(self):

        top = ttk.Frame(self, padding=10)
        top.pack(fill=tk.X)

        ttk.Label(top, text="Search (ID, formula or name):").pack(
            side=tk.LEFT
        )

        ttk.Entry(top, textvariable=self.search_var, width=30).pack(
            side=tk.LEFT, padx=8
        )

        ttk.Checkbutton(
            top,
            text="Common gases only",
            variable=self.common_only_var,
        ).pack(side=tk.LEFT, padx=10)

        self.count_var = tk.StringVar()
        ttk.Label(top, textvariable=self.count_var).pack(side=tk.RIGHT)

        columns = ("id", "formula", "name", "mw", "cas", "model")

        frame = ttk.Frame(self, padding=(10, 0))
        frame.pack(fill=tk.BOTH, expand=True)

        self.tree = ttk.Treeview(
            frame, columns=columns, show="headings", height=18
        )

        headings = {
            "id": ("PYroMat ID", 120),
            "formula": ("Formula", 100),
            "name": ("Name", 280),
            "mw": ("Molar mass, kg/kmol", 140),
            "cas": ("CAS number", 110),
            "model": ("Model", 70),
        }

        for key, (text, width) in headings.items():
            self.tree.heading(key, text=text)
            self.tree.column(key, width=width, anchor=tk.W)

        scrollbar = ttk.Scrollbar(
            frame, orient=tk.VERTICAL, command=self.tree.yview
        )
        self.tree.configure(yscrollcommand=scrollbar.set)

        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

        # Double-click selects the gas
        self.tree.bind("<Double-1>", lambda event: self.use_selected())

        bottom = ttk.Frame(self, padding=10)
        bottom.pack(fill=tk.X)

        ttk.Button(
            bottom, text="Use selected gas", command=self.use_selected
        ).pack(side=tk.LEFT)

        ttk.Button(bottom, text="Close", command=self.destroy).pack(
            side=tk.RIGHT
        )

    def load_rows(self):
        """Build the row list: (id, formula, name, mw, cas, model)."""

        common_ids = {item[0] for item in COMMON_GAS_TABLE}
        common_names = {item[0]: item[2] for item in COMMON_GAS_TABLE}

        self.all_rows = []

        try:
            for gas_id, model, mw, cas, name in load_pyromat_gas_table():
                formula = gas_id.split(".", 1)[1]
                self.all_rows.append(
                    (gas_id, formula, name or common_names.get(gas_id, ""),
                     mw, cas, model)
                )
        except Exception:
            # PYroMat table unavailable: use the built-in list only
            self.all_rows = []

        # Make sure the common gases are always present
        known = {row[0] for row in self.all_rows}

        for gas_id, formula, name in COMMON_GAS_TABLE:
            if gas_id not in known:
                self.all_rows.append((gas_id, formula, name, "", "", ""))

        self.common_ids = common_ids

    def refresh_table(self):
        """Apply the search text and the 'common only' filter."""

        text = self.search_var.get().strip().lower()
        common_only = self.common_only_var.get()

        self.tree.delete(*self.tree.get_children())

        shown = 0

        for row in self.all_rows:
            if common_only and row[0] not in self.common_ids:
                continue

            if text and text not in " ".join(row).lower():
                continue

            self.tree.insert("", tk.END, values=row)
            shown += 1

        self.count_var.set(f"{shown} of {len(self.all_rows)} gases")

    def use_selected(self):

        selection = self.tree.selection()

        if not selection:
            messagebox.showinfo(
                "No gas selected", "Select a gas from the list first."
            )
            return

        gas_id = self.tree.item(selection[0])["values"][0]

        self.on_select(str(gas_id))
        self.destroy()


# ---------------------------------------------------------------------------
# Simplified diagrams for the main window
# ---------------------------------------------------------------------------

SMALL_LABELS = {"p-V": ("V", "p"), "T-s": ("s", "T")}

# Simplified diagrams: normalized ideal gas (R = 1, p1 = V1 = T1 = 1)
EXPANSION_RATIO = 2.0
DEFAULT_POLYTROPIC_N = 1.3


def schematic_exponent(process, reversibility, gamma, n_user=None):
    """Exponent n of p V^n = constant for the simplified diagram."""

    if process == "Adiabatic":
        if reversibility == "Reversible":
            return gamma

        # Non-reversible adiabatic: the user value, or a typical value
        # between 1 and gamma (entropy is generated)
        return n_user if n_user is not None else 0.5 * (1.0 + gamma)

    if process == "Polytropic":
        return n_user if n_user is not None else DEFAULT_POLYTROPIC_N

    if process == "Isothermal":
        return 1.0

    if process == "Isobaric":
        return 0.0

    if process == "Isochoric":
        return None

    raise ValueError(f"Unknown process: {process}")


def schematic_process_data(process, reversibility, gamma, n_user=None,
                           points=60):
    """
    Simplified process from state 1 to state 2 (normalized units).

    Returns arrays V, p, T, s (s in units of R). Isochoric: p doubles.
    Other processes: V doubles. s = ln(T) / (gamma - 1) + ln(V).
    """

    n = schematic_exponent(process, reversibility, gamma, n_user)

    if n is None:
        V = np.ones(points)
        p = np.linspace(1.0, EXPANSION_RATIO, points)
    else:
        V = np.linspace(1.0, EXPANSION_RATIO, points)
        p = V ** (-n)

    T = p * V
    s = np.log(T) / (gamma - 1.0) + np.log(V)

    if process == "Adiabatic" and reversibility == "Reversible":
        s = np.zeros(points)

    return {"V": V, "p": p, "T": T, "s": s}


def style_small_axes(ax, diagram, background):
    """Empty axes for the small diagrams (no ticks, L-shaped frame)."""

    ax.clear()
    ax.set_facecolor(background)

    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    x_label, y_label = SMALL_LABELS[diagram]

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(x_label, fontsize=8, loc="right", labelpad=5)
    ax.set_ylabel(y_label, fontsize=8, loc="top", rotation=0, labelpad=10)


def draw_small_process(ax, data, diagram):
    """Draw the simplified process: line, direction arrow, points 1 and 2."""

    if diagram == "p-V":
        x, y = data["V"], data["p"]
    else:
        x, y = data["s"], data["T"]

    ax.plot(x, y, color="black", linewidth=1.3)

    middle = len(x) // 2

    ax.add_patch(
        FancyArrowPatch(
            (x[middle - 1], y[middle - 1]),
            (x[middle + 1], y[middle + 1]),
            arrowstyle="-|>",
            mutation_scale=12,
            color="black",
            zorder=5,
        )
    )

    ends = ((1, 0, -1), (2, -1, 0))

    for number, index, other in ends:
        ax.plot(x[index], y[index], "o", color="black", markersize=3)
        ax.annotate(
            str(number),
            (x[index], y[index]),
            fontsize=9,
            xytext=(
                8 if x[index] >= x[other] else -14,
                6 if y[index] >= y[other] else -14,
            ),
            textcoords="offset points",
        )

    ax.margins(0.20)


# ---------------------------------------------------------------------------
# Plot window
# ---------------------------------------------------------------------------

class ProcessPlotWindow(tk.Toplevel):

    def __init__(self, parent, title, result, plot_type):
        super().__init__(parent)

        self.title(title)
        self.geometry("1350x900")
        self.minsize(1200, 750)

        self.result = result
        self.plot_type = plot_type

        self.create_widgets()
        self.draw_plot()

    def create_widgets(self):

        main = ttk.Frame(self, padding=10)
        main.pack(fill=tk.BOTH, expand=True)

        plot_frame = ttk.LabelFrame(
            main,
            text=f"{self.plot_type} diagram",
            padding=10,
        )
        plot_frame.pack(
            fill=tk.BOTH,
            expand=True,
            side=tk.LEFT,
            padx=(0, 10),
        )

        self.figure = Figure(figsize=(8, 6), dpi=100)
        self.axes = self.figure.add_subplot(111)

        self.canvas = FigureCanvasTkAgg(
            self.figure,
            master=plot_frame,
        )
        self.canvas.draw()

        self.canvas.get_tk_widget().pack(
            fill=tk.BOTH,
            expand=True,
        )

        toolbar = NavigationToolbar2Tk(self.canvas, plot_frame)
        toolbar.update()
        toolbar.pack(side=tk.BOTTOM, fill=tk.X)

        # Row with the "save as image" controls, shown above the toolbar
        save_row = ttk.Frame(plot_frame)
        save_row.pack(side=tk.BOTTOM, fill=tk.X, pady=(6, 0))

        ttk.Button(
            save_row,
            text="Save diagram as image...",
            command=self.save_figure,
        ).pack(side=tk.LEFT)

        ttk.Label(save_row, text="Resolution (DPI):").pack(
            side=tk.LEFT, padx=(15, 5)
        )

        # DPI only affects raster formats (PNG, JPEG).
        # PDF and SVG are vector formats and stay sharp at any zoom.
        self.dpi_var = tk.StringVar(value="300")

        ttk.Combobox(
            save_row,
            textvariable=self.dpi_var,
            values=["150", "300", "600"],
            width=6,
            state="readonly",
        ).pack(side=tk.LEFT)

        # Keyboard shortcut for this window
        self.bind("<Control-s>", self.save_figure)

        results_frame = ttk.LabelFrame(
            main,
            text="Calculation and gas properties",
            padding=10,
        )
        results_frame.pack(
            fill=tk.BOTH,
            expand=True,
            side=tk.LEFT,
            anchor=tk.N,
        )

        self.results_text = tk.Text(
            results_frame,
            width=52,
            height=38,
            wrap=tk.WORD,
        )
        self.results_text.pack(fill=tk.BOTH, expand=True)

        self.show_results()

    def state_properties_text(self, state_number, properties):

        return [
            f"State {state_number}:",
            f"  p  = {properties['p'] / 100.0:.6g} bar",
            f"  T  = {properties['T']:.6g} K",
            f"  rho = {properties['rho']:.6g} kg/m3",
            f"  v  = {properties['v']:.6g} m3/kg",
            f"  R  = {properties['R']:.6g} kJ/(kg K)",
            f"  M  = {properties['mw']:.6g} kg/kmol",
            f"  cp = {properties['cp']:.6g} kJ/(kg K)",
            f"  cv = {properties['cv']:.6g} kJ/(kg K)",
            f"  gamma = {properties['gamma']:.6g}",
            f"  h  = {properties['h']:.6g} kJ/kg",
            f"  u  = {properties['u']:.6g} kJ/kg",
            f"  s  = {properties['s']:.6g} kJ/(kg K)",
        ]

    def result_text_lines(self):

        result = self.result
        properties_1 = result["properties_1"]
        properties_2 = result["properties_2"]

        lines = [
            f"Gas ID: {result['gas_id']}",
            f"Process: {result['process']}",
            f"Reversibility: {result['reversibility']}",
            "",
        ]

        lines.extend(self.state_properties_text(1, properties_1))
        lines.append("")
        lines.extend(self.state_properties_text(2, properties_2))

        lines.extend([
            "",
            "Process properties:",
            f"  n = {result['n']:.6g}",
            f"  gamma at state 1 = {result['gamma_1']:.6g}",
            f"  gamma at state 2 = {result['gamma_2']:.6g}",
            "",
            "Energy results:",
            f"  W  = {result['W']:.6g} kJ",
            f"  Q  = {result['Q']:.6g} kJ",
            f"  dU = {result['delta_u']:.6g} kJ",
            f"  dH = {result['delta_h']:.6g} kJ",
            f"  ds = {result['delta_s']:.6g} kJ/(kg K)",
        ])

        if result["process"] == "Adiabatic":
            lines.extend([
                "",
                "Adiabatic process:",
                "  Q = 0",
            ])

            if result["reversibility"] == "Reversible":
                lines.extend([
                    "  Reversible adiabatic process is isentropic.",
                    "  Entropy generation = 0.",
                    "  T-s diagram is a vertical line.",
                ])
            else:
                lines.extend([
                    "  Non-reversible adiabatic process.",
                    "  Entropy is generated inside the system.",
                    "  T-s diagram is not vertical.",
                ])

        return lines

    def show_results(self):

        self.results_text.delete("1.0", tk.END)
        self.results_text.insert(
            "1.0",
            "\n".join(self.result_text_lines()),
        )

    def save_figure(self, event=None):
        """Save the current diagram as PNG, JPEG, PDF or SVG."""

        # Suggest a name: diagram type, gas, process, timestamp
        default_name = (
            f"{self.plot_type}_{self.result['gas_id']}_"
            f"{self.result['process']}_"
            f"{datetime.now():%Y%m%d_%H%M%S}.png"
        )

        file_path = filedialog.asksaveasfilename(
            parent=self,
            title="Save diagram as image",
            defaultextension=".png",
            initialfile=default_name,
            filetypes=[
                ("PNG image", "*.png"),
                ("JPEG image", "*.jpg"),
                ("PDF document", "*.pdf"),
                ("SVG vector image", "*.svg"),
            ],
        )

        # The user cancelled the dialog
        if not file_path:
            return

        try:
            # The format is taken from the file extension.
            # bbox_inches="tight" trims empty margins around the plot;
            # facecolor="white" avoids a transparent background.
            # The signature is part of the figure, so it is saved too.
            self.figure.savefig(
                file_path,
                dpi=int(self.dpi_var.get()),
                bbox_inches="tight",
                facecolor="white",
            )

            messagebox.showinfo(
                "Image saved",
                f"Diagram saved to:\n{file_path}",
                parent=self,
            )

        except Exception as error:
            messagebox.showerror(
                "Save error",
                str(error),
                parent=self,
            )

    def add_state_markers(self, x1, y1, x2, y2):

        self.axes.scatter(
            [x1, x2],
            [y1, y2],
            color="red",
            s=60,
            zorder=6,
        )

        self.axes.annotate(
            "1",
            (x1, y1),
            xytext=(8, 8),
            textcoords="offset points",
            fontsize=11,
            fontweight="bold",
        )

        self.axes.annotate(
            "2",
            (x2, y2),
            xytext=(8, 8),
            textcoords="offset points",
            fontsize=11,
            fontweight="bold",
        )

    def add_direction_arrow(self, x_values, y_values):

        if len(x_values) < 2:
            return

        arrow = FancyArrowPatch(
            (x_values[0], y_values[0]),
            (x_values[-1], y_values[-1]),
            arrowstyle="-|>",
            mutation_scale=20,
            color="darkred",
            linewidth=1.5,
            alpha=0.65,
            zorder=5,
        )

        self.axes.add_patch(arrow)

    def draw_plot(self):

        result = self.result

        (
            V_values,
            p_values,
            T_values,
            s_values,
        ) = generate_process_data(result)

        V_plot = V_values * 1.0e6
        p_plot = p_values / 100.0

        self.axes.clear()
        self.axes.grid(True)

        if self.plot_type == "p-V":

            self.axes.plot(
                V_plot,
                p_plot,
                linewidth=2.5,
                color="tab:blue",
                label=result["process"],
            )

            if result["V1"] != result["V2"]:
                self.axes.fill_between(
                    V_plot,
                    p_plot,
                    0,
                    color="tab:blue",
                    alpha=0.18,
                    label="Boundary work area",
                )

            self.add_state_markers(
                result["V1"] * 1.0e6,
                result["p1"] / 100.0,
                result["V2"] * 1.0e6,
                result["p2"] / 100.0,
            )

            self.add_direction_arrow(V_plot, p_plot)

            self.axes.set_xlabel("Volume, cm3")
            self.axes.set_ylabel("Pressure, bar")
            self.axes.set_title("p-V diagram")

        elif self.plot_type == "T-V":

            self.axes.plot(
                V_plot,
                T_values,
                linewidth=2.5,
                color="tab:green",
                label=result["process"],
            )

            self.add_state_markers(
                result["V1"] * 1.0e6,
                result["T1"],
                result["V2"] * 1.0e6,
                result["T2"],
            )

            self.add_direction_arrow(V_plot, T_values)

            self.axes.set_xlabel("Volume, cm3")
            self.axes.set_ylabel("Temperature, K")
            self.axes.set_title("T-V diagram")

        elif self.plot_type == "p-T":

            self.axes.plot(
                p_plot,
                T_values,
                linewidth=2.5,
                color="tab:orange",
                label=result["process"],
            )

            self.add_state_markers(
                result["p1"] / 100.0,
                result["T1"],
                result["p2"] / 100.0,
                result["T2"],
            )

            self.add_direction_arrow(p_plot, T_values)

            self.axes.set_xlabel("Pressure, bar")
            self.axes.set_ylabel("Temperature, K")
            self.axes.set_title("p-T diagram")

        elif self.plot_type == "T-s":

            if (
                result["process"] == "Adiabatic"
                and result["reversibility"] == "Reversible"
            ):
                s_constant = s_values[0]

                self.axes.plot(
                    [s_constant, s_constant],
                    [T_values[0], T_values[-1]],
                    linewidth=2.5,
                    color="tab:red",
                    label="Reversible adiabatic (isentropic)",
                )

            else:
                self.axes.plot(
                    s_values,
                    T_values,
                    linewidth=2.5,
                    color="tab:red",
                    label=result["process"],
                )

            self.add_state_markers(
                s_values[0],
                T_values[0],
                s_values[-1],
                T_values[-1],
            )

            self.add_direction_arrow(
                s_values,
                T_values,
            )

            self.axes.set_xlabel("Entropy, kJ/(kg K)")
            self.axes.set_ylabel("Temperature, K")
            self.axes.set_title("T-s diagram")

        self.axes.legend(fontsize=10)

        # Leave a thin strip at the bottom (3 percent of the figure
        # height) so the signature does not overlap the axis labels.
        self.figure.tight_layout(rect=[0, 0.03, 1, 1])

        # Signature: part of the figure, so it also appears in saved
        # PNG, JPEG, PDF and SVG files.
        self.figure.text(
            0.99,
            0.008,
            DIAGRAM_SIGNATURE,
            ha="right",
            va="bottom",
            fontsize=8,
            color="gray",
        )

        self.canvas.draw()


# ---------------------------------------------------------------------------
# Main GUI application
# ---------------------------------------------------------------------------

class ThermoApp(tk.Tk):

    def __init__(self):
        super().__init__()

        self.title(f"{APP_NAME} - {APP_SUBTITLE}")
        self.geometry("1100x980")
        self.minsize(1100, 900)

        self.gas = None
        self.gamma = None
        self.result = None

        self.create_menu()
        self.create_widgets()

    # -----------------------------------------------------------------
    # Small diagrams in the main window
    # -----------------------------------------------------------------

    def background_rgb(self):
        """Background colour of the main window as a matplotlib RGB."""

        style = ttk.Style(self)
        color = (
            style.lookup("TLabelframe", "background")
            or style.lookup("TFrame", "background")
            or self.cget("bg")
        )

        return tuple(c / 65535 for c in self.winfo_rgb(color))

    @staticmethod
    def rgb_to_hex(rgb):
        r, g, b = (int(round(c * 255)) for c in rgb)
        return f"#{r:02x}{g:02x}{b:02x}"

    def draw_blank_diagrams(self):
        """Empty small diagrams (no gas loaded yet)."""

        bg = self.background_rgb()

        style_small_axes(self.axes_pv, "p-V", bg)
        style_small_axes(self.axes_ts, "T-s", bg)

        self.canvas.draw()

    def refresh_small_diagrams(self, event=None):
        """
        Draw the simplified p-V and T-s diagrams of the selected process.

        Nothing is drawn until the gas properties are loaded, because the
        shape of the curves depends on gamma of the gas.
        """

        if self.gas is None or self.gamma is None:
            self.draw_blank_diagrams()
            return

        try:
            n_user = parse_optional_float(self.n_var.get())
        except ValueError:
            n_user = None

        data = schematic_process_data(
            self.process_var.get(),
            self.reversibility_var.get(),
            self.gamma,
            n_user,
        )

        bg = self.background_rgb()

        for axes, diagram in ((self.axes_pv, "p-V"), (self.axes_ts, "T-s")):
            style_small_axes(axes, diagram, bg)
            draw_small_process(axes, data, diagram)

        self.canvas.draw()

    # -----------------------------------------------------------------
    # Menu bar
    # -----------------------------------------------------------------

    def create_menu(self):
        """Build the menu bar: File, Gas, Help."""

        menubar = tk.Menu(self)

        file_menu = tk.Menu(menubar, tearoff=False)
        file_menu.add_command(
            label="Export results to CSV...",
            accelerator="Ctrl+S",
            command=self.export_results_csv,
        )
        file_menu.add_command(
            label="Clear inputs",
            command=self.clear_inputs,
        )
        file_menu.add_separator()
        file_menu.add_command(label="Exit", command=self.destroy)
        menubar.add_cascade(label="File", menu=file_menu)

        gas_menu = tk.Menu(menubar, tearoff=False)
        gas_menu.add_command(
            label="Gas names...",
            command=self.open_gas_names,
        )
        gas_menu.add_command(
            label="How to enter a gas",
            command=lambda: self.show_text_window(
                "How to enter a gas", GAS_HELP_TEXT
            ),
        )
        menubar.add_cascade(label="Gas", menu=gas_menu)

        help_menu = tk.Menu(menubar, tearoff=False)
        help_menu.add_command(
            label="How to use the program",
            command=lambda: self.show_text_window(
                "How to use the program", HELP_TEXT
            ),
        )
        help_menu.add_command(
            label="Process equations",
            command=lambda: self.show_text_window(
                "Process equations", PROCESS_HELP_TEXT
            ),
        )
        help_menu.add_separator()
        help_menu.add_command(label="About", command=self.show_about)
        menubar.add_cascade(label="Help", menu=help_menu)

        self.config(menu=menubar)

        # Keyboard shortcut for CSV export (main window)
        self.bind("<Control-s>", lambda event: self.export_results_csv())

    def open_gas_names(self):
        GasNamesWindow(self, on_select=self.select_gas_from_list)

    def select_gas_from_list(self, gas_id):
        """Called by the gas list: set the gas ID and load its data."""

        self.gas_var.set(gas_id)
        self.load_gas_properties()

    def show_text_window(self, title, text):
        """Show read-only help text in a scrollable window."""

        window = tk.Toplevel(self)
        window.title(title)
        window.geometry("640x520")

        frame = ttk.Frame(window, padding=10)
        frame.pack(fill=tk.BOTH, expand=True)

        text_widget = tk.Text(frame, wrap=tk.WORD, font=("Consolas", 10))
        scrollbar = ttk.Scrollbar(
            frame, orient=tk.VERTICAL, command=text_widget.yview
        )
        text_widget.configure(yscrollcommand=scrollbar.set)

        text_widget.insert("1.0", text)
        text_widget.config(state="disabled")

        text_widget.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y)

    def show_about(self):
        messagebox.showinfo(
            "About",
            f"{APP_NAME}\n"
            f"{APP_SUBTITLE}\n"
            f"Version {APP_VERSION}\n\n"
            "Ideal-gas state-change calculator with\n"
            "adiabatic, polytropic, isothermal, isobaric and\n"
            "isochoric processes.\n\n"
            "Credits\n"
            f"Author: {APP_AUTHOR}\n"
            f"{APP_CREDITS}\n"
            f"{APP_COPYRIGHT}. All rights reserved.\n\n"
            "Built with\n"
            f"PYroMat {getattr(pm, '__version__', 'unknown')} "
            "(gas properties)\n"
            "Matplotlib (diagrams)\n"
            "Tkinter (interface)",
        )

    # -----------------------------------------------------------------
    # GUI construction
    # -----------------------------------------------------------------

    def create_widgets(self):

        main = ttk.Frame(self, padding=10)
        main.pack(fill=tk.BOTH, expand=True)

        # Bottom items are packed FIRST so they are never cut off when the
        # window is short: the copyright line and the diagrams
        ttk.Label(
            main,
            text=f"{APP_COPYRIGHT}  |  {APP_CREDITS}",
            foreground="gray40",
        ).pack(side=tk.BOTTOM, anchor=tk.E, pady=(8, 0))

        frame_plots = ttk.LabelFrame(
            main,
            text="4. Process visualization",
            padding=10,
        )
        frame_plots.pack(side=tk.BOTTOM, fill=tk.X, pady=(10, 0))

        frame_gas = ttk.LabelFrame(
            main,
            text="1. Ideal gas, process and reversibility",
            padding=10,
        )
        frame_gas.pack(fill=tk.X, pady=(0, 10))

        ttk.Label(frame_gas, text="PYroMat gas ID:").grid(
            row=0, column=0, sticky=tk.E
        )

        self.gas_var = tk.StringVar(value="ig.air")

        self.gas_combo = ttk.Combobox(
            frame_gas,
            textvariable=self.gas_var,
            values=COMMON_GASES,
            width=20,
        )
        self.gas_combo.grid(row=0, column=1, sticky=tk.W)

        ttk.Label(frame_gas, text="Select process:").grid(
            row=1, column=0, sticky=tk.E
        )

        self.process_var = tk.StringVar(value=PROCESSES[0])

        self.process_combo = ttk.Combobox(
            frame_gas,
            textvariable=self.process_var,
            values=PROCESSES,
            state="readonly",
            width=20,
        )
        self.process_combo.grid(row=1, column=1, sticky=tk.W)

        ttk.Label(frame_gas, text="Reversibility:").grid(
            row=2, column=0, sticky=tk.E
        )

        self.reversibility_var = tk.StringVar(
            value=REVERSIBILITY_OPTIONS[0]
        )

        self.reversibility_combo = ttk.Combobox(
            frame_gas,
            textvariable=self.reversibility_var,
            values=REVERSIBILITY_OPTIONS,
            state="readonly",
            width=20,
        )
        self.reversibility_combo.grid(row=2, column=1, sticky=tk.W)

        ttk.Label(frame_gas, text="Polytropic exponent n:").grid(
            row=3, column=0, sticky=tk.E
        )

        # Entry for the polytropic exponent n.
        # Its enabled/disabled state is managed by update_n_field_state().
        self.n_var = tk.StringVar()

        self.n_entry = ttk.Entry(
            frame_gas,
            textvariable=self.n_var,
            width=10,
        )
        self.n_entry.grid(row=3, column=1, sticky=tk.W)

        # Gray hint text next to the n field. It tells the user why the
        # field is enabled or disabled for the current selection.
        self.n_hint_var = tk.StringVar()

        ttk.Label(
            frame_gas,
            textvariable=self.n_hint_var,
            foreground="gray40",
        ).grid(row=3, column=2, columnspan=2, sticky=tk.W, padx=20)

        ttk.Label(
            frame_gas,
            text="Overlay polytropic exponents:"
        ).grid(row=4, column=0, sticky=tk.E)

        self.overlay_var = tk.StringVar(
            value="0.8, 1.0, 1.2, 1.4"
        )

        self.overlay_entry = ttk.Entry(
            frame_gas,
            textvariable=self.overlay_var,
            width=25,
        )
        self.overlay_entry.grid(row=4, column=1, sticky=tk.W)

        ttk.Button(
            frame_gas,
            text="Load gas properties",
            command=self.load_gas_properties,
        ).grid(row=5, column=0, columnspan=2, pady=5, sticky=tk.W)

        self.R_var = tk.StringVar(value="R = --- kJ/(kg K)")
        self.mw_var = tk.StringVar(value="M = --- kg/kmol")
        self.gamma_var = tk.StringVar(value="gamma = ---")
        self.theoretical_n_var = tk.StringVar(value="n = ---")

        ttk.Label(frame_gas, textvariable=self.R_var).grid(
            row=0, column=2, sticky=tk.W, padx=20
        )

        ttk.Label(frame_gas, textvariable=self.mw_var).grid(
            row=0, column=3, sticky=tk.W, padx=20
        )

        ttk.Label(frame_gas, textvariable=self.gamma_var).grid(
            row=1, column=3, sticky=tk.W, padx=20
        )

        ttk.Label(frame_gas, textvariable=self.theoretical_n_var).grid(
            row=2, column=3, sticky=tk.W, padx=20
        )

        # Process combobox: two handlers run on every change.
        # 1) update_theoretical_n refreshes the "n = ..." info label.
        # 2) update_n_field_state enables or disables the n entry.
        # add="+" appends the second handler. Without it, the second
        # bind() call would replace the first one.
        self.process_combo.bind(
            "<<ComboboxSelected>>",
            self.update_theoretical_n,
        )

        self.process_combo.bind(
            "<<ComboboxSelected>>",
            self.update_n_field_state,
            add="+",
        )

        # Reversibility combobox: it also affects whether n is needed,
        # because Adiabatic + Non-reversible requires a user-defined n.
        self.reversibility_combo.bind(
            "<<ComboboxSelected>>",
            self.update_n_field_state,
        )

        # Apply the correct state once at startup, because no
        # combobox event has fired yet. With the defaults (Adiabatic,
        # Reversible) the n field starts disabled.
        self.update_n_field_state()

        # Input and results frames

        input_results_frame = ttk.Frame(main)
        input_results_frame.pack(fill=tk.BOTH, expand=False)

        frame_input = ttk.LabelFrame(
            input_results_frame,
            text="2. Enter known state values",
            padding=10,
        )
        frame_input.pack(
            fill=tk.BOTH,
            expand=True,
            side=tk.LEFT,
            anchor=tk.N,
            padx=(0, 10),
        )

        frame_results = ttk.LabelFrame(
            input_results_frame,
            text="3. Calculated state and gas properties",
            padding=10,
        )
        frame_results.pack(
            fill=tk.BOTH,
            expand=True,
            side=tk.LEFT,
            anchor=tk.N,
        )

        self.state_vars = {
            "p1": tk.StringVar(),
            "p2": tk.StringVar(),
            "T1": tk.StringVar(),
            "T2": tk.StringVar(),
            "V1": tk.StringVar(),
            "V2": tk.StringVar(),
        }

        labels = {
            "p1": "Initial pressure, bar:",
            "p2": "Final pressure, bar:",
            "V1": "Initial volume, cm3:",
            "V2": "Final volume, cm3:",
            "T1": "Initial temperature, K:",
            "T2": "Final temperature, K:",
        }

        input_order = ["p1", "p2", "V1", "V2", "T1", "T2"]

        for row, key in enumerate(input_order):

            ttk.Label(frame_input, text=labels[key]).grid(
                row=row,
                column=0,
                sticky=tk.E,
                pady=3,
            )

            entry = ttk.Entry(
                frame_input,
                textvariable=self.state_vars[key],
                width=15,
            )
            entry.grid(
                row=row,
                column=1,
                padx=5,
                pady=3,
            )

        ttk.Button(
            frame_input,
            text="Calculate state values",
            command=self.calculate,
        ).grid(
            row=6,
            column=0,
            columnspan=2,
            pady=10,
            sticky=tk.EW,
        )

        ttk.Button(
            frame_input,
            text="Clear inputs",
            command=self.clear_inputs,
        ).grid(
            row=7,
            column=0,
            columnspan=2,
            sticky=tk.EW,
        )

        # Export button. It stays usable at all times, but the handler
        # warns the user if no calculation has been done yet.
        ttk.Button(
            frame_input,
            text="Export results to CSV",
            command=self.export_results_csv,
        ).grid(
            row=8,
            column=0,
            columnspan=2,
            pady=(5, 0),
            sticky=tk.EW,
        )

        self.result_text = tk.Text(
            frame_results,
            width=58,
            height=18,
            wrap=tk.NONE,
        )
        self.result_text.pack(fill=tk.BOTH, expand=True)

        # Process visualization: small simplified diagrams (filled by
        # "Load gas properties") and buttons for the full-size diagrams

        bg = self.background_rgb()

        plot_inner = ttk.Frame(frame_plots)
        plot_inner.pack()

        # One small figure with two simple diagrams side by side
        self.figure = Figure(figsize=(7.0, 1.6), dpi=100, facecolor=bg)
        self.axes_pv = self.figure.add_axes([0.07, 0.20, 0.37, 0.70])
        self.axes_ts = self.figure.add_axes([0.57, 0.20, 0.37, 0.70])
        self.canvas = FigureCanvasTkAgg(self.figure, master=plot_inner)

        widget = self.canvas.get_tk_widget()
        widget.config(bg=self.rgb_to_hex(bg), highlightthickness=0)
        widget.pack(side=tk.LEFT)

        self.draw_blank_diagrams()

        # The small diagrams follow the process, the reversibility and n
        self.process_combo.bind(
            "<<ComboboxSelected>>",
            self.refresh_small_diagrams,
            add="+",
        )
        self.reversibility_combo.bind(
            "<<ComboboxSelected>>",
            self.refresh_small_diagrams,
            add="+",
        )
        self.n_entry.bind("<FocusOut>", self.refresh_small_diagrams)
        self.n_entry.bind("<Return>", self.refresh_small_diagrams)

        # Buttons for the full-size diagrams, right of the small diagrams
        button_col = ttk.Frame(plot_inner)
        button_col.pack(side=tk.LEFT, padx=(20, 0))

        diagram_buttons = [
            ("p-V diagram", "p-V", 0, 0),
            ("T-V diagram", "T-V", 0, 1),
            ("p-T diagram", "p-T", 1, 0),
            ("T-s diagram", "T-s", 1, 1),
        ]

        for text, plot_type, row, column in diagram_buttons:
            ttk.Button(
                button_col,
                text=text,
                width=16,
                command=lambda t=plot_type: self.open_plot_window(t),
            ).grid(row=row, column=column, padx=4, pady=4)

    # -----------------------------------------------------------------
    # GUI actions
    # -----------------------------------------------------------------

    def load_gas_properties(self):

        try:
            gas_id = self.gas_var.get().strip()

            self.gas = get_gas_object(gas_id)

            reference_temperature = 300.0
            reference_pressure = 101.325

            properties = get_state_properties(
                self.gas,
                reference_temperature,
                reference_pressure,
            )

            self.R_var.set(
                f"R = {properties['R']:.5f} kJ/(kg K)"
            )

            self.mw_var.set(
                f"M = {properties['mw']:.5f} kg/kmol"
            )

            self.gamma_var.set(
                f"gamma = {properties['gamma']:.5f} @ 300 K"
            )

            self.update_theoretical_n()

            # The small diagrams depend on gamma of the loaded gas
            self.gamma = properties["gamma"]
            self.refresh_small_diagrams()

        except Exception as error:
            messagebox.showerror(
                "Gas property error",
                str(error),
            )

    def update_theoretical_n(self, event=None):

        if self.gas is None:
            self.theoretical_n_var.set("n = ---")
            return

        process_name = self.process_var.get()

        if process_name == "Adiabatic":
            self.theoretical_n_var.set(
                "n = gamma (reversible adiabatic)"
            )

        elif process_name == "Polytropic":
            self.theoretical_n_var.set("n = user-defined")

        elif process_name == "Isothermal":
            self.theoretical_n_var.set("n = 1.00000")

        elif process_name == "Isobaric":
            self.theoretical_n_var.set("n = 0.00000")

        elif process_name == "Isochoric":
            self.theoretical_n_var.set("n = infinity")

        else:
            self.theoretical_n_var.set("n = ---")

    def update_n_field_state(self, event=None):
        """
        Enable the n entry only when the user must provide n.

        n is user-defined in two cases:
          - Polytropic process (n can be any positive value).
          - Non-reversible adiabatic process (n must differ from gamma,
            because the isentropic path no longer applies).

        In all other cases n is fixed by the physics, so the field is
        cleared and disabled:
          - Reversible adiabatic: n = gamma (computed automatically)
          - Isothermal: n = 1
          - Isobaric:   n = 0
          - Isochoric:  n = infinity

        The event argument is required because tkinter passes an event
        object when this method is used as a binding. It is None when
        the method is called directly.
        """

        process_name = self.process_var.get()
        reversibility = self.reversibility_var.get()

        # True only for the two cases where the user supplies n.
        n_required = (
            process_name == "Polytropic"
            or (
                process_name == "Adiabatic"
                and reversibility == "Non-reversible"
            )
        )

        if n_required:
            # Allow typing in the field and show a context-specific hint.
            self.n_entry.config(state="normal")

            if process_name == "Polytropic":
                self.n_hint_var.set("Required for polytropic process")
            else:
                self.n_hint_var.set(
                    "Required for non-reversible adiabatic "
                    "(n different from gamma)"
                )
        else:
            # Clear the value BEFORE disabling the field. A disabled
            # entry cannot be edited by the user, and a stale value
            # from an earlier selection must not reach solve_process().
            self.n_var.set("")
            self.n_entry.config(state="disabled")
            self.n_hint_var.set("Not used for this process")

    def clear_inputs(self):

        for variable in self.state_vars.values():
            variable.set("")

        self.n_var.set("")
        self.result_text.delete("1.0", tk.END)
        self.refresh_small_diagrams()

    def parse_overlay_exponents(self):

        text = self.overlay_var.get().strip()

        if text == "":
            return []

        exponents = []

        for item in text.split(","):
            item = item.strip()

            if item == "":
                continue

            try:
                value = float(item)
            except ValueError:
                raise ValueError(
                    f"Invalid polytropic exponent: '{item}'"
                )

            if value <= 0:
                raise ValueError(
                    "Polytropic exponents must be greater than zero."
                )

            exponents.append(value)

        return exponents

    def calculate(self):

        try:
            if self.gas is None:
                raise ValueError(
                    "Load gas properties before calculating."
                )

            process_name = self.process_var.get()
            reversibility = self.reversibility_var.get()

            gas_id = self.gas_var.get().strip()

            p1_bar = parse_optional_float(self.state_vars["p1"].get())
            p2_bar = parse_optional_float(self.state_vars["p2"].get())
            T1 = parse_optional_float(self.state_vars["T1"].get())
            T2 = parse_optional_float(self.state_vars["T2"].get())
            V1_cm3 = parse_optional_float(self.state_vars["V1"].get())
            V2_cm3 = parse_optional_float(self.state_vars["V2"].get())

            # n_var is always empty when the field is disabled, so
            # n_input is None for processes that do not use it.
            n_input = parse_optional_float(self.n_var.get())

            # Convert GUI units (bar, cm3) to internal units (kPa, m3)
            p1 = None if p1_bar is None else p1_bar * 100.0
            p2 = None if p2_bar is None else p2_bar * 100.0

            V1 = None if V1_cm3 is None else V1_cm3 * 1.0e-6
            V2 = None if V2_cm3 is None else V2_cm3 * 1.0e-6

            result = solve_process(
                process_name=process_name,
                reversibility=reversibility,
                p1=p1,
                T1=T1,
                V1=V1,
                p2=p2,
                T2=T2,
                V2=V2,
                gas=self.gas,
                gas_id=gas_id,
                n_input=n_input,
            )

            self.result = result

            self.show_results(result)

        except Exception as error:
            messagebox.showerror(
                "Calculation error",
                str(error),
            )

    def show_results(self, result):

        self.result_text.delete("1.0", tk.END)

        properties_1 = result["properties_1"]
        properties_2 = result["properties_2"]

        lines = [
            f"Gas ID: {result['gas_id']}",
            f"Process: {result['process']}",
            f"Reversibility: {result['reversibility']}",
            "",
            "State 1:",
            f"  p1 = {result['p1'] / 100.0:.6g} bar",
            f"  T1 = {result['T1']:.6g} K",
            f"  V1 = {result['V1'] * 1.0e6:.6g} cm3",
            f"  m  = {result['m']:.6g} kg",
            f"  rho1 = {properties_1['rho']:.6g} kg/m3",
            f"  v1 = {properties_1['v']:.6g} m3/kg",
            f"  R1 = {properties_1['R']:.6g} kJ/(kg K)",
            f"  M1 = {properties_1['mw']:.6g} kg/kmol",
            f"  cp1 = {properties_1['cp']:.6g} kJ/(kg K)",
            f"  cv1 = {properties_1['cv']:.6g} kJ/(kg K)",
            f"  gamma1 = {properties_1['gamma']:.6g}",
            f"  h1 = {properties_1['h']:.6g} kJ/kg",
            f"  u1 = {properties_1['u']:.6g} kJ/kg",
            f"  s1 = {properties_1['s']:.6g} kJ/(kg K)",
            "",
            "State 2:",
            f"  p2 = {result['p2'] / 100.0:.6g} bar",
            f"  T2 = {result['T2']:.6g} K",
            f"  V2 = {result['V2'] * 1.0e6:.6g} cm3",
            f"  m  = {result['m']:.6g} kg",
            f"  rho2 = {properties_2['rho']:.6g} kg/m3",
            f"  v2 = {properties_2['v']:.6g} m3/kg",
            f"  R2 = {properties_2['R']:.6g} kJ/(kg K)",
            f"  M2 = {properties_2['mw']:.6g} kg/kmol",
            f"  cp2 = {properties_2['cp']:.6g} kJ/(kg K)",
            f"  cv2 = {properties_2['cv']:.6g} kJ/(kg K)",
            f"  gamma2 = {properties_2['gamma']:.6g}",
            f"  h2 = {properties_2['h']:.6g} kJ/kg",
            f"  u2 = {properties_2['u']:.6g} kJ/kg",
            f"  s2 = {properties_2['s']:.6g} kJ/(kg K)",
            "",
            "Process properties:",
            f"  n = {result['n']:.6g}",
            f"  gamma at state 1 = {result['gamma_1']:.6g}",
            f"  gamma at state 2 = {result['gamma_2']:.6g}",
            "",
            "Energy results:",
            f"  W  = {result['W']:.6g} kJ",
            f"  Q  = {result['Q']:.6g} kJ",
            f"  dU = {result['delta_u']:.6g} kJ",
            f"  dH = {result['delta_h']:.6g} kJ",
            f"  ds = {result['delta_s']:.6g} kJ/(kg K)",
        ]

        if result["process"] == "Adiabatic":
            lines.extend([
                "",
                "Adiabatic process:",
                "  Q = 0",
            ])

            if result["reversibility"] == "Reversible":
                lines.extend([
                    "  Reversible adiabatic process is isentropic.",
                    "  Entropy generation = 0.",
                    "  T-s diagram is a vertical line.",
                ])
            else:
                lines.extend([
                    "  Non-reversible adiabatic process.",
                    "  Entropy is generated inside the system.",
                    "  T-s diagram is not vertical.",
                ])

        self.result_text.insert("1.0", "\n".join(lines))

    def open_plot_window(self, plot_type):

        if self.result is None:
            messagebox.showwarning(
                "No calculation",
                "Calculate state values before opening a diagram.",
            )
            return

        try:
            title = (
                f"{plot_type} diagram - "
                f"{self.result['gas_id']} - "
                f"{self.result['process']} - "
                f"{self.result['reversibility']}"
            )

            ProcessPlotWindow(
                parent=self,
                title=title,
                result=self.result,
                plot_type=plot_type,
            )

        except Exception as error:
            messagebox.showerror(
                "Plot error",
                str(error),
            )

    def export_results_csv(self):
        """Save the latest calculation result to a CSV file."""

        if self.result is None:
            messagebox.showwarning(
                "No calculation",
                "Calculate state values before exporting.",
            )
            return

        # Suggest a file name containing gas, process and a timestamp
        default_name = (
            f"{self.result['gas_id']}_{self.result['process']}_"
            f"{datetime.now():%Y%m%d_%H%M%S}.csv"
        )

        file_path = filedialog.asksaveasfilename(
            title="Export results to CSV",
            defaultextension=".csv",
            initialfile=default_name,
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )

        # The user cancelled the dialog
        if not file_path:
            return

        try:
            # utf-8-sig lets Excel read the file correctly (including
            # the copyright sign); newline="" prevents blank lines
            # on Windows.
            with open(
                file_path, "w", newline="", encoding="utf-8-sig"
            ) as file:
                writer = csv.writer(file)
                writer.writerow(
                    ["Section", "Quantity", "Unit", "Value"]
                )
                writer.writerows(build_csv_rows(self.result))

            messagebox.showinfo(
                "Export complete",
                f"Results saved to:\n{file_path}",
            )

        except Exception as error:
            messagebox.showerror(
                "Export error",
                str(error),
            )


# ---------------------------------------------------------------------------
# Run application
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    # The macOS menu name must be set before the Tk window exists
    set_macos_app_name(APP_NAME)

    app = ThermoApp()
    app.mainloop()