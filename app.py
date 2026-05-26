"""
Speciation Diagram App
======================
Interactive web app for plotting hydrometallurgical speciation diagrams.

Systems implemented:
  - Ca(II) hydrolysis : Ca2+, CaOH+, Ca(OH)2(aq), Ca(OH)2(s) vs. pH
  - Ni(II) hydrolysis : Ni2+, NiOH+, Ni(OH)2(aq), Ni(OH)2(s) vs. pH
  - Fe(III) hydrolysis: Fe3+ hydrolysis and Fe(OH)3(s) vs. pH
  - Cd(II)-Cl       : fraction vs. log[Cl-]
  - Pb(II)-Cl       : fraction vs. log[Cl-]
  - Cu(II)-NH3/OH   : fraction vs. [NH3], with Cu(OH)2(s) competition
  - Ni(II)-NH3/OH   : fraction vs. pH, with Ni(OH)2(s) competition
  - Au(III)-Cl-OH   : fraction vs. pH
  - Fe(III)-Cl      : fraction vs. log[Cl-]
  - Fe(III)-Cl-H2O  : hematite-controlled solubility vs. pH and log[Cl-]
  - Pt(IV)-Cl       : solubility window vs. pH and log[Cl-]

All calculations use the excess-ligand approximation (free ~ total).
A warning is surfaced when the approximation is dubious.
"""

import json
import numpy as np
from flask import Flask, render_template, request, jsonify

app = Flask(__name__)


# -----------------------------------------------------------------------------
# Stability constant data
# -----------------------------------------------------------------------------
# All values are simplified 25 C, low ionic-strength constants with idealised
# activity behaviour unless a temperature-dependent model is specified.

SYSTEMS = {
    "ca_hydrolysis": {
        "title": "Ca(II) hydrolysis",
        "x_label": "pH",
        "x_range": [4, 14],
        "metal": "Ca",
        "charge": 2,
        "species": [
            {"name": "Ca<sup>2+</sup>", "hydrolysis_n": 0, "step_pK": "", "overall_log_k": 0.0},
            {"name": "CaOH<sup>+</sup>", "hydrolysis_n": 1, "step_pK": 12.7, "overall_log_k": -12.7},
            {
                "name": "Ca(OH)<sub>2</sub>(aq)",
                "hydrolysis_n": 2,
                "step_pK": 14.6,
                "overall_log_k": -27.3,
            },
        ],
        "default_total_metal_log": -2,
        "total_metal_log_min": -8,
        "total_metal_log_max": 0,
        "kind": "metal_hydrolysis",
        "max_cn": 0,
        "solid": {
            "name": "Ca(OH)<sub>2</sub>(s)",
            "stoich_oh": 2,
            "ksp": 5.5e-6,
        },
        "pKw_298": 14.0,
        "notes": (
            "Dilute Ca(II) hydrolysis for CaCl<sub>2</sub> or Ca(NO<sub>3</sub>)<sub>2</sub>. "
            "The first hydrolysis step is Ca<sup>2+</sup> + H<sub>2</sub>O &hArr; "
            "CaOH<sup>+</sup> + H<sup>+</sup> with pK<sub>1</sub> &asymp; 12.7. "
            "Because hydrolysis is very weak, the calculated unadjusted salt-solution pH "
            "stays close to neutral and nearly all dissolved calcium remains Ca<sup>2+</sup>. "
            "Ca(OH)<sub>2</sub>(aq) and Ca(OH)<sub>2</sub>(s) become important only in the "
            "strongly alkaline, high-calcium region."
        ),
    },
    "ni_hydrolysis": {
        "title": "Ni(II) hydrolysis",
        "x_label": "pH",
        "x_range": [4, 14],
        "metal": "Ni",
        "charge": 2,
        "species": [
            {
                "name": "Ni<sup>2+</sup>",
                "hydrolysis_n": 0,
                "step_pK": "",
                "overall_log_k": 0.0,
            },
            {
                "name": "NiOH<sup>+</sup>",
                "hydrolysis_n": 1,
                "step_pK": 9.4,
                "overall_log_k": -9.4,
            },
            {
                "name": "Ni(OH)<sub>2</sub>(aq)",
                "hydrolysis_n": 2,
                "step_pK": 9.9,
                "overall_log_k": -19.3,
            },
        ],
        "default_total_metal_log": -2,
        "total_metal_log_min": -8,
        "kind": "metal_hydrolysis",
        "max_cn": 0,
        "total_metal_log_max": -3,
        "solid": {
            "name": "Ni(OH)<sub>2</sub>(s)",
            "stoich_oh": 2,
            "ksp": 2.7512266080599717e-16,
        },
        "Ksp_ni_oh2_298": 2.7512266080599717e-16,
        "pKw_298": 14.0,
        "notes": (
            "Dilute mononuclear Ni(II) hydrolysis below 10<sup>-3</sup> M total Ni. "
            "The first dissociation is Ni<sup>2+</sup> + H<sub>2</sub>O &hArr; "
            "NiOH<sup>+</sup> + H<sup>+</sup> with pK<sub>1</sub> = 9.4 "
            "(Martell &amp; Smith, 1976). The second is NiOH<sup>+</sup> + "
            "H<sub>2</sub>O &hArr; Ni(OH)<sub>2</sub>(aq) + H<sup>+</sup> with "
            "pK<sub>2</sub> &asymp; 9.9 (Baes &amp; Mesmer, 1976). "
            "Ni(OH)<sub>2</sub>(s) appears when K<sub>sp</sub> caps free "
            "Ni<sup>2+</sup>."
        ),
    },
    "fe_hydrolysis": {
        "title": "Fe(III) hydrolysis",
        "x_label": "pH",
        "x_range": [0, 8],
        "metal": "Fe",
        "charge": 3,
        "species": [
            {"name": "Fe<sup>3+</sup>", "hydrolysis_n": 0, "step_pK": "", "overall_log_k": 0.0},
            {"name": "FeOH<sup>2+</sup>", "hydrolysis_n": 1, "step_pK": 2.2, "overall_log_k": -2.2},
            {"name": "Fe(OH)<sub>2</sub><sup>+</sup>", "hydrolysis_n": 2, "step_pK": 3.5, "overall_log_k": -5.7},
            {"name": "Fe(OH)<sub>3</sub>(aq)", "hydrolysis_n": 3, "step_pK": 6.0, "overall_log_k": -11.7},
        ],
        "default_total_metal_log": -6,
        "total_metal_log_min": -8,
        "total_metal_log_max": -3,
        "kind": "metal_hydrolysis",
        "max_cn": 0,
        "solid": {
            "name": "Fe(OH)<sub>3</sub>(s)",
            "stoich_oh": 3,
            "ksp": 2.8e-39,
        },
        "pKw_298": 14.0,
        "notes": (
            "Dilute Fe(III) hydrolysis for FeCl<sub>3</sub> or Fe(NO<sub>3</sub>)<sub>3</sub>. "
            "Fe(III) hydrolyzes strongly, so the calculated unadjusted salt-solution pH is "
            "acidic even at low concentration. The Fe(OH)<sub>3</sub>(s) line uses a representative "
            "K<sub>sp</sub> value to show why ferric solutions precipitate as pH rises."
        ),
    },
    "first_hydrolysis_table": {
        "title": "First hydrolysis pH comparison",
        "x_label": "",
        "x_range": [0, 1],
        "metal": "",
        "species": [
            {"name": "Ca<sup>2+</sup>", "charge": 2, "pK1": 12.7, "product": "CaOH<sup>+</sup>"},
            {"name": "Mg<sup>2+</sup>", "charge": 2, "pK1": 11.4, "product": "MgOH<sup>+</sup>"},
            {"name": "Mn<sup>2+</sup>", "charge": 2, "pK1": 10.6, "product": "MnOH<sup>+</sup>"},
            {"name": "Co<sup>2+</sup>", "charge": 2, "pK1": 9.6, "product": "CoOH<sup>+</sup>"},
            {"name": "Fe<sup>2+</sup>", "charge": 2, "pK1": 9.5, "product": "FeOH<sup>+</sup>"},
            {"name": "Ni<sup>2+</sup>", "charge": 2, "pK1": 9.4, "product": "NiOH<sup>+</sup>"},
            {"name": "Zn<sup>2+</sup>", "charge": 2, "pK1": 9.1, "product": "ZnOH<sup>+</sup>"},
            {"name": "Cu<sup>2+</sup>", "charge": 2, "pK1": 7.5, "product": "CuOH<sup>+</sup>"},
            {"name": "Al<sup>3+</sup>", "charge": 3, "pK1": 5.0, "product": "AlOH<sup>2+</sup>"},
            {"name": "Fe<sup>3+</sup>", "charge": 3, "pK1": 2.2, "product": "FeOH<sup>2+</sup>"},
        ],
        "default_total_metal_log": -6,
        "kind": "hydrolysis_summary_table",
        "max_cn": 0,
        "notes": (
            "First-hydrolysis-only comparison for chloride or nitrate salts. The calculation "
            "uses M<sup>z+</sup> + H<sub>2</sub>O &hArr; MOH<sup>(z-1)+</sup> + H<sup>+</sup>, "
            "the listed pK<sub>1</sub>, water autoionization, and the analytical metal "
            "concentration C. Later hydrolysis steps and hydroxide precipitation are omitted "
            "so the acidifying effect of the first hydrolysis step can be compared directly. "
            "The square-root estimate treats [H<sup>+</sup>] &asymp; (CK<sub>1</sub>)<sup>1/2</sup>."
        ),
    },
    "cn_acid_base": {
        "title": "Cyanide acid-base speciation",
        "x_label": "pH",
        "x_range": [4, 14],
        "metal": "",
        "species": [
            {"name": "HCN(aq)", "charge": 0},
            {"name": "CN<sup>-</sup>", "charge": -1},
        ],
        "default_total_metal_log": -4,
        "hide_total_metal_control": True,
        "kind": "acid_base",
        "max_cn": 0,
        "pKa": 9.2,
        "acid": "HCN(aq)",
        "base": "CN<sup>-</sup>",
        "notes": (
            "HCN/CN<sup>-</sup> acid-base distribution as a function of imposed pH. "
            "The buffer point is pH = pK<sub>a</sub> = 9.2, where HCN(aq) and "
            "CN<sup>-</sup> have equal fractions. Under ideal dilute assumptions the "
            "fractions depend on pH and pK<sub>a</sub>, not on total cyanide concentration."
        ),
    },
    "sulfuric_acid": {
        "title": "Sulfuric acid speciation",
        "x_label": "Total analytical H<sub>2</sub>SO<sub>4</sub> (M)",
        "y_label": "Fraction of original acid protons",
        "x_range": [-4, 0],
        "metal": "",
        "species": [
            {"name": "H<sub>2</sub>SO<sub>4</sub>(aq)", "charge": 0},
            {"name": "HSO<sub>4</sub><sup>-</sup>", "charge": -1},
            {"name": "SO<sub>4</sub><sup>2-</sup>", "charge": -2},
        ],
        "default_total_metal_log": -4,
        "hide_total_metal_control": True,
        "kind": "sulfuric_acid",
        "max_cn": 0,
        "log_k_so4_h": 1.98,
        "log_k_hso4_h": -3.0,
        "notes": (
            "Sulfuric acid hydrogen distribution as a function of total analytical acid concentration. "
            "The equations are entered in the Sill&eacute;n and Martell association direction: "
            "SO<sub>4</sub><sup>2-</sup> + H<sup>+</sup> &hArr; HSO<sub>4</sub><sup>-</sup> "
            "with log K = 1.98, and HSO<sub>4</sub><sup>-</sup> + H<sup>+</sup> &hArr; "
            "H<sub>2</sub>SO<sub>4</sub>(aq) with log K &asymp; -3. This is equivalent to "
            "pK<sub>a2</sub> = 1.98 and pK<sub>a1</sub> &asymp; -3 in the acid-dissociation direction. "
            "The plotted fractions track where the original acid protons reside: bound in "
            "H<sub>2</sub>SO<sub>4</sub>, bound in HSO<sub>4</sub><sup>-</sup>, or free as H<sup>+</sup>."
        ),
    },
    "pb_cl": {
        "title": "Pb(II)-Cl",
        "x_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [-4, 2],
        "metal": "Pb",
        # Overall formation constants from Example speciation/3c - Speciation.pptx, slide 23.
        "species": [
            {"name": "Pb<sup>2+</sup>", "n": 0, "log_beta": 0.00},
            {"name": "PbCl<sup>+</sup>", "n": 1, "log_beta": 1.60},
            {"name": "PbCl<sub>2</sub>(aq)", "n": 2, "log_beta": 1.78},
            {"name": "PbCl<sub>3</sub><sup>-</sup>", "n": 3, "log_beta": 1.68},
            {"name": "PbCl<sub>4</sub><sup>2-</sup>", "n": 4, "log_beta": 1.48},
        ],
        "default_total_metal_log": -2,
        "kind": "ml_log",
        "supports_total_ligand_axis": True,
        "max_cn": 4,
        "notes": (
            "Pb(II) chloride speciation vs. free [Cl<sup>-</sup>], using log &beta; values "
            "from the Pb-Cl speciation slide: 1.60, 1.78, 1.68, and 1.48 for "
            "PbCl<sup>+</sup> through PbCl<sub>4</sub><sup>2-</sup>. In total-chloride mode, "
            "free chloride is solved from the chloride mass balance. The difference between "
            "free and total chloride becomes visible when total Pb is comparable with total chloride."
        ),
    },
    "cd_cl": {
        "title": "Cd(II)-Cl",
        "x_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [-3, 1],   # 1e-3 to 10 M
        "metal": "Cd",
        "species": [
            {"name": "Cd<sup>2+</sup>",            "n": 0, "log_beta": 0.00},
            {"name": "CdCl<sup>+</sup>",           "n": 1, "log_beta": 1.98},
            {"name": "CdCl<sub>2</sub>",           "n": 2, "log_beta": 2.60},
            {"name": "CdCl<sub>3</sub><sup>-</sup>", "n": 3, "log_beta": 2.40},
            {"name": "CdCl<sub>4</sub><sup>2-</sup>", "n": 4, "log_beta": 1.70},
        ],
        "default_total_metal_log": -4,  # 1e-4 M
        "kind": "ml_log",  # fraction vs. log[L]
        "max_cn": 4,
        "notes": (
            "Cd(II) speciation vs. free [Cl<sup>-</sup>]. Constants at I = 0, "
            "25 &deg;C. At [Cl<sup>-</sup>] = 0.01 M the dominant species are "
            "Cd<sup>2+</sup> and CdCl<sup>+</sup>; at 4 M the higher "
            "chlorocomplexes dominate."
        ),
    },
    "pb_cl_solubility": {
        "title": "Pb(II)-Cl solubility",
        "x_label": "Free [Cl<sup>-</sup>] (M)",
        "y_label": "Fraction of total Pb",
        "x_range": [-4, 1],
        "metal": "Pb",
        "species": [
            {"name": "Pb<sup>2+</sup>", "n": 0, "log_beta": 0.00},
            {"name": "PbCl<sup>+</sup>", "n": 1, "log_beta": 1.60},
            {"name": "PbCl<sub>2</sub>(aq)", "n": 2, "log_beta": 1.78},
            {"name": "PbCl<sub>3</sub><sup>-</sup>", "n": 3, "log_beta": 1.68},
            {"name": "PbCl<sub>4</sub><sup>2-</sup>", "n": 4, "log_beta": 1.48},
        ],
        "default_total_metal_log": -4,
        "kind": "pb_cl_solubility",
        "max_cn": 4,
        "ksp_pbcl2": 1.5e-5,
        "notes": (
            "Pb(II)-Cl inventory diagram at imposed free chloride. The calculation first "
            "distributes total Pb among aqueous Pb-Cl complexes, then applies the "
            "PbCl<sub>2</sub>(s) saturation cap using K<sub>sp</sub> = "
            "[Pb<sup>2+</sup>][Cl<sup>-</sup>]<sup>2</sup> = 1.5 &times; 10<sup>-5</sup>. "
            "Any Pb above the dissolved solubility is tracked as PbCl<sub>2</sub>(s)."
        ),
    },
    "meissner": {
        "title": "Meissner mixed-electrolyte activities",
        "x_label": "",
        "x_range": [0, 1],
        "metal": "",
        "species": [
            {"name": "NaCl", "q25": 2.23, "cation": "Na<sup>+</sup>", "anion": "Cl<sup>-</sup>"},
            {"name": "KCl", "q25": 0.91, "cation": "K<sup>+</sup>", "anion": "Cl<sup>-</sup>"},
            {"name": "MgCl<sub>2</sub>", "q25": 2.90, "cation": "Mg<sup>2+</sup>", "anion": "Cl<sup>-</sup>"},
            {"name": "NiCl<sub>2</sub>", "q25": 2.33, "cation": "Ni<sup>2+</sup>", "anion": "Cl<sup>-</sup>"},
            {"name": "Na<sub>2</sub>SO<sub>4</sub>", "q25": -1.94, "cation": "Na<sup>+</sup>", "anion": "SO<sub>4</sub><sup>2-</sup>"},
            {"name": "K<sub>2</sub>SO<sub>4</sub>", "q25": -0.25, "cation": "K<sup>+</sup>", "anion": "SO<sub>4</sub><sup>2-</sup>"},
            {"name": "MgSO<sub>4</sub>", "q25": 0.15, "cation": "Mg<sup>2+</sup>", "anion": "SO<sub>4</sub><sup>2-</sup>"},
            {"name": "NaNO<sub>3</sub>", "q25": -0.39, "cation": "Na<sup>+</sup>", "anion": "NO<sub>3</sub><sup>-</sup>"},
            {"name": "KNO<sub>3</sub>", "q25": -2.33, "cation": "K<sup>+</sup>", "anion": "NO<sub>3</sub><sup>-</sup>"},
            {"name": "NH<sub>4</sub>NO<sub>3</sub>", "q25": -1.15, "cation": "NH<sub>4</sub><sup>+</sup>", "anion": "NO<sub>3</sub><sup>-</sup>"},
            {"name": "HCl", "q25": 6.69, "cation": "H<sup>+</sup>", "anion": "Cl<sup>-</sup>"},
        ],
        "default_total_metal_log": -4,
        "hide_total_metal_control": True,
        "kind": "meissner",
        "max_cn": 0,
        "default_temp_c": 25,
        "notes": (
            "Meissner mixed-electrolyte activity-coefficient calculator for strong electrolytes. "
            "Inputs are treated as molalities, which is the concentration scale used in the "
            "Meissner equations. The embedded q values are the 25 &deg;C constants reported or "
            "used in the Meissner paper examples; NiCl<sub>2</sub> is fitted to the supplied "
            "1.5 molal calibration point. Water activity is calculated from the Gibbs-Duhem "
            "integral and mixed-solution product rule."
        ),
    },
    "fe_cl": {
        "title": "Fe(III)-Cl",
        "x_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [-2, 1],
        "metal": "Fe",
        "species": [
            {"name": "Fe<sup>3+</sup>", "n": 0, "thermo_id": "Fe3+"},
            {"name": "FeCl<sup>2+</sup>", "n": 1, "thermo_id": "FeCl_2plus"},
            {"name": "FeCl<sub>2</sub><sup>+</sup>", "n": 2, "thermo_id": "FeCl2_plus"},
            {"name": "FeCl<sub>3</sub>(aq)", "n": 3, "thermo_id": "FeCl3(aq)"},
            {"name": "FeCl<sub>4</sub><sup>-</sup>", "n": 4, "thermo_id": "FeCl4-"},
        ],
        "default_total_metal_log": -2,
        "default_temp_k": 298,
        "supported_temp_k": [298, 333, 373, 423, 473],
        "kind": "fe_cl_thermo",
        "max_cn": 4,
        "notes": (
            "Fe(III) speciation vs. free [Cl<sup>-</sup>]. Formation constants are calculated "
            "from species &Delta;G&deg;(T): log &beta;<sub>n</sub>(T) = -&Delta;G&deg;/(2.303RT). "
            "The aqueous ionic species use Criss-Cobble entropy functions. The underlying data "
            "and provenance notes are visible in the NBS Thermo Data tab."
        ),
    },
    "fe_hematite_sol": {
        "title": "Fe(III)-Cl-H<sub>2</sub>O hematite solubility",
        "x_label": "pH",
        "y_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [0, 4],
        "y_range": [-3, 1],
        "metal": "Fe",
        "species": [
            {"name": "Fe<sup>3+</sup>", "n": 0, "log_beta": 0.0},
            {"name": "FeCl<sup>2+</sup>", "n": 1, "log_beta": 1.5},
            {"name": "FeCl<sub>2</sub><sup>+</sup>", "n": 2, "log_beta": 2.1},
            {"name": "FeCl<sub>3</sub>", "n": 3, "log_beta": 1.1},
            {"name": "FeCl<sub>4</sub><sup>-</sup>", "n": 4, "log_beta": -0.8},
        ],
        "default_total_metal_log": -2,
        "default_temp_k": 298,
        "supported_temp_k": [298, 333, 373, 423, 473],
        "kind": "fe_hematite_solubility",
        "max_cn": 4,
        "notes": (
            "Hematite-controlled Fe(III) solubility. The free Fe<sup>3+</sup> cap is calculated "
            "from Fe<sub>2</sub>O<sub>3</sub>(s) + 6H<sup>+</sup> &hArr; 2Fe<sup>3+</sup> + "
            "3H<sub>2</sub>O using the Assignment 1 thermodynamic table and Criss-Cobble "
            "simple-cation entropy constants. Total dissolved Fe is then amplified by chloride "
            "complexation using beta values calculated from &Delta;G&deg;(T)."
        ),
    },
    "pt_sol": {
        "title": "Pt(IV) chloride solubility window",
        "x_label": "pH",
        "y_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [0, 5],
        "y_range": [-3, 1],
        "metal": "Pt",
        # Simplified solubility model:
        #   Pt(OH)4(s) + 6 Cl- + 4 H+ <=> [PtCl6]2- + 4 H2O
        #   log[Pt]diss = logK25 + 6 log[Cl-] - 4 pH
        "species": [
            {
                "name": "Pt(OH)<sub>4</sub>(s) + 6Cl<sup>-</sup> + 4H<sup>+</sup> &hArr; [PtCl<sub>6</sub>]<sup>2-</sup> + 4H<sub>2</sub>O",
                "log_K_25": 2.0,
            },
        ],
        "default_total_metal_log": -4,
        "kind": "pt_solubility",
        "max_cn": 6,
        "notes": (
            "Simplified model for oxidized Pt(IV): Pt(OH)<sub>4</sub>(s) + 6Cl<sup>-</sup> + "
            "4H<sup>+</sup> &hArr; [PtCl<sub>6</sub>]<sup>2-</sup> + 4H<sub>2</sub>O. "
            "The heatmap shows log dissolved Pt as [PtCl<sub>6</sub>]<sup>2-</sup>; the black "
            "line marks the selected target dissolved-Pt contour. Temperature dependence is not "
            "shown until Pt Criss-Cobble thermodynamic data are available."
        ),
    },
    "au_cl_oh": {
        "title": "Au(III)-Cl-OH",
        "x_label": "pH",
        "x_range": [0, 14],
        "metal": "Au",
        # Mixed chloro-hydroxo species. Equilibrium:
        #   [AuCl(4-n)(OH)n]- + Cl- ⇌ [AuCl(5-n)(OH)(n-1)]- + OH-   (for stepwise replacement)
        # We use stepwise K values for ligand substitution Cl- by OH-.
        # Reference values (Vlassopoulos & Wood 1990, Peck et al. 1991, simplified):
        #   K1 (AuCl4- -> AuCl3OH-)   : log K = -7.0 + log([OH]/[Cl])
        # Easier formulation: write each species relative to [AuCl4-] using effective constants.
        #   [AuCl(4-n)(OH)n] / [AuCl4] = K_n * ([OH]/[Cl])^n
        # Taking literature log K (overall) for replacement of n Cl by n OH:
        #   n=1: log K = 6.5    (i.e. AuCl3OH-)
        #   n=2: log K = 12.0
        #   n=3: log K = 17.0
        #   n=4: log K = 21.5  (Au(OH)4-)
        # These are EFFECTIVE constants for the swap; species are calculated as
        # fractions of total Au.
        "species": [
            {"name": "[AuCl<sub>4</sub>]<sup>-</sup>",                              "swap_n": 0, "log_K_swap": 0.0},
            {"name": "[AuCl<sub>3</sub>(OH)]<sup>-</sup>",                          "swap_n": 1, "log_K_swap": 6.5},
            {"name": "[AuCl<sub>2</sub>(OH)<sub>2</sub>]<sup>-</sup>",              "swap_n": 2, "log_K_swap": 12.0},
            {"name": "[AuCl(OH)<sub>3</sub>]<sup>-</sup>",                          "swap_n": 3, "log_K_swap": 17.0},
            {"name": "[Au(OH)<sub>4</sub>]<sup>-</sup>",                            "swap_n": 4, "log_K_swap": 21.5},
        ],
        "default_total_metal_log": -3,
        "default_cl": 1.0,
        "kind": "au_cl_oh",
        "max_cn": 4,
        "notes": (
            "Au(III) chloro-hydroxo speciation vs. pH at fixed free [Cl<sup>-</sup>]. "
            "Below pH ~3, [AuCl<sub>4</sub>]<sup>-</sup> dominates. Mixed species grow in "
            "between pH 4 and 8; [Au(OH)<sub>4</sub>]<sup>-</sup> dominates above pH ~9. "
            "Effective swap constants are simplified literature values."
        ),
    },
    "cu_nh3": {
        "title": "Cu(II)-NH<sub>3</sub> / Cu(OH)<sub>2</sub>(s)",
        "x_label": "[NH<sub>3</sub>] (M)",
        "x_range": [0.001, 5.0],   # linear scale here; will display log-x option
        "metal": "Cu",
        # Stepwise log K for Cu-amine:
        #   log K1=4.1, log K2=3.5, log K3=2.9, log K4=2.1
        # => log beta values:
        "species": [
            {"name": "Cu<sup>2+</sup>",                            "n": 0, "log_beta": 0.0},
            {"name": "[Cu(NH<sub>3</sub>)]<sup>2+</sup>",          "n": 1, "log_beta": 4.1},
            {"name": "[Cu(NH<sub>3</sub>)<sub>2</sub>]<sup>2+</sup>", "n": 2, "log_beta": 7.6},
            {"name": "[Cu(NH<sub>3</sub>)<sub>3</sub>]<sup>2+</sup>", "n": 3, "log_beta": 10.5},
            {"name": "[Cu(NH<sub>3</sub>)<sub>4</sub>]<sup>2+</sup>", "n": 4, "log_beta": 12.6},
        ],
        "default_total_metal_log": -2,  # 0.01 M Cu(OH)2 nominal
        "kind": "cu_nh3",
        "max_cn": 4,
        "Ksp_cu_oh2": 2.2e-20,
        "Kb_nh3": 1.8e-5,
        "notes": (
            "Cu(II) amine speciation with Cu(OH)<sub>2</sub>(s) competition. "
            "The pH is set self-consistently by NH<sub>3</sub> hydrolysis "
            "(weak-base approximation, [OH<sup>-</sup>] = &radic;(K<sub>b</sub>&middot;[NH<sub>3</sub>])). "
            "Below a critical [NH<sub>3</sub>], Cu(OH)<sub>2</sub>(s) is stable and only a "
            "small fraction of Cu is in solution. Above it, the tetraammine grows in and "
            "all Cu dissolves."
        ),
    },
    "ni_nh3_h2o": {
        "title": "Ni(II)-NH<sub>3</sub>-H<sub>2</sub>O",
        "x_label": "pH",
        "x_range": [0.1, 14.1],
        "metal": "Ni",
        "species": [
            {
                "name": "Ni<sup>2+</sup>",
                "n": 0,
                "log_beta_298": 0.0,
                "log_beta_333": 0.0,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)]<sup>2+</sup>",
                "n": 1,
                "log_beta_298": 2.7168698300661536,
                "log_beta_333": 2.3929018569012395,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)<sub>2</sub>]<sup>2+</sup>",
                "n": 2,
                "log_beta_298": 5.433739660132307,
                "log_beta_333": 4.745034884505892,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)<sub>3</sub>]<sup>2+</sup>",
                "n": 3,
                "log_beta_298": 6.538015784610805,
                "log_beta_333": 5.623489415468058,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)<sub>4</sub>]<sup>2+</sup>",
                "n": 4,
                "log_beta_298": 7.660561160981274,
                "log_beta_333": 6.546020023587952,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)<sub>5</sub>]<sup>2+</sup>",
                "n": 5,
                "log_beta_298": 8.324791927399005,
                "log_beta_333": 7.030758717004283,
            },
            {
                "name": "[Ni(NH<sub>3</sub>)<sub>6</sub>]<sup>2+</sup>",
                "n": 6,
                "log_beta_298": 9.253663447719312,
                "log_beta_333": 7.720168430680061,
            },
        ],
        "default_total_metal_log": -6,
        "default_total_nh3": 6.0,
        "default_temp_k": 298,
        "supported_temp_k": [298, 333, 373, 423, 473, 573, 653],
        "kind": "ni_nh3_h2o",
        "max_cn": 6,
        "notes": (
            "Ni(II)-ammonia-water speciation vs. pH using beta values from the "
            "Ni calculation workbook. Elevated-temperature beta values are calculated from "
            "workbook &Delta;G&deg;(T) values using the Criss-Cobble average heat-capacity table, "
            "not van't Hoff scaling. The calculation includes NH<sub>4</sub><sup>+</sup>/NH<sub>3</sub> "
            "buffering, ammonia mass balance, and Ni(OH)<sub>2</sub>(s) competition."
        ),
    },
    "nbs_thermo": {
        "title": "NBS Thermo Data",
        "x_label": "",
        "x_range": [0, 1],
        "metal": "",
        "species": [
            {"name": "Curated thermodynamic rows", "source": "NBS / source tables / calibrated rows"},
        ],
        "default_total_metal_log": -4,
        "kind": "thermo_table",
        "max_cn": 0,
        "notes": (
            "Discoverable thermodynamic data used for temperature calculations. Rows marked as "
            "calibrated are provisional rows derived from the 298 K reference beta values until the "
            "corresponding scanned NBS rows are manually transcribed."
        ),
    },
}


# Thermodynamic data extracted from Example speciation/Ni Calc Sheet Assignment 2 - 2021.xls.
# G values are kJ/mol, S and heat capacities are J/mol/K. For aqueous ions and
# complexes, avg_cp is the workbook's Criss-Cobble average heat capacity from
# 298 K to T. For neutral/solid species with Cp coefficients, use the workbook
# Cp = A + B*10^-3*T + C*10^5*T^-2 + D*10^-6*T^2 expression.
NI_THERMO = {
    "H2O": {
        "kind": "cp",
        "g298": -237.141,
        "s298": 69.948,
        "cp": [186.884, -464.247, -19.565, 548.631],
    },
    "NH3": {
        "kind": "cp",
        "g298": -26.5,
        "s298": 111.3,
        "cp": [507.818, -1522.307, -107.965, 1656.854],
    },
    "NH4+": {
        "kind": "avg_cp",
        "g298": -79.31,
        "s298": 113.4,
        "avg_cp": {
            333: 109.5456,
            373: 140.85856,
            423: 139.06688,
            473: 153.10752,
            573: 170.00384,
            653: 183.69792,
        },
    },
    "Ni2+": {
        "kind": "avg_cp",
        "g298": -43.9,
        "s298": -128.9,
        "avg_cp": {
            333: 216.1497,
            373: 286.41922,
            423: 295.41956,
            473: 317.88324,
            573: -1511.52688,
            653: -1511.52688,
        },
    },
    "Ni(OH)2": {
        "kind": "cp",
        "g298": -447.2,
        "s298": 88.0,
        "cp": [92.949, 13.372, -13.278, 0.006],
    },
    "Ni(NH3)1": {
        "kind": "avg_cp",
        "g298": -85.9,
        "s298": -17.300000000000008,
        "avg_cp": {333: 170.9517, 373: 224.70442, 423: 229.12916, 473: 248.02164, 573: 274.92488, 653: 300.59694},
    },
    "Ni(NH3)2": {
        "kind": "avg_cp",
        "g298": -127.9,
        "s298": 86.69999999999999,
        "avg_cp": {333: 128.8317, 373: 167.19242, 423: 167.35316, 473: 182.91764, 573: 202.95688, 653: 220.41294},
    },
    "Ni(NH3)3": {
        "kind": "avg_cp",
        "g298": -160.7,
        "s298": 184.99999999999997,
        "avg_cp": {333: 89.0202, 373: 112.83252, 423: 108.96296, 473: 121.38184, 573: 134.93328, 653: 144.62364},
    },
    "Ni(NH3)4": {
        "kind": "avg_cp",
        "g298": -193.61,
        "s298": 288.29999999999995,
        "avg_cp": {333: 47.1837, 373: 55.70762, 423: 47.60276, 473: 56.71604, 573: 63.44968, 653: 64.97934},
    },
    "Ni(NH3)5": {
        "kind": "avg_cp",
        "g298": -223.9,
        "s298": 386.6,
        "avg_cp": {333: 7.3722, 373: 1.34772, 423: -10.78744, 473: -4.81976, 573: -4.57392, 653: -10.80996},
    },
    "Ni(NH3)6": {
        "kind": "avg_cp",
        "g298": -255.7,
        "s298": 478.9,
        "avg_cp": {333: -30.0093, 373: -49.69418, 423: -65.61364, 473: -62.59956, 573: -68.44552, 653: -81.97326},
    },
}


# Thermodynamic data for hematite-controlled Fe(III) solubility. Fe2O3 data are
# from the Assignment 1 table. H2O reuses the standard workbook row
# already embedded above, which carries the same Cp coefficients and the
# conventional liquid-water entropy.
NBS_THERMO = {
    "H2O": {
        "display": "H<sub>2</sub>O(l)",
        "phase": "liquid",
        "kind": "cp",
        "g298": -237.141,
        "s298": 69.948,
        "cp": [186.884, -464.247, -19.565, 548.631],
        "source": "NBS/source tables",
        "note": "Cp polynomial row used for water in the calculation workbook and source data.",
    },
    "Fe2O3": {
        "display": "Fe<sub>2</sub>O<sub>3</sub>(s), hematite",
        "phase": "solid",
        "kind": "cp",
        "g298": -744.30,
        "s298": 87.400,
        "cp": [143.566, -36.323, -31.433, 71.792],
        "source": "NBS/source tables",
        "note": "Hematite row from the Assignment 1 thermodynamic table.",
    },
    "Fe3+": {
        "display": "Fe<sup>3+</sup>",
        "phase": "aqueous ion",
        "kind": "criss_cobble",
        "g298": -17.59,
        "s298": -276.940,
        "charge": 3,
        "ion_type": "simple_cation",
        "source": "NBS/source tables",
        "note": "Ferric ion row from the Assignment 1 table; temperature by Criss-Cobble simple-cation constants.",
    },
    "Cl-": {
        "display": "Cl<sup>-</sup>",
        "phase": "aqueous ion",
        "kind": "criss_cobble",
        "g298": -131.228,
        "s298": 56.5,
        "charge": -1,
        "ion_type": "simple_anion",
        "source": "NBS",
        "note": "Baseline chloride ion row; temperature by Criss-Cobble simple-anion constants.",
    },
    "FeCl_2plus": {
        "display": "FeCl<sup>2+</sup>",
        "phase": "aqueous ion",
        "kind": "criss_cobble",
        "g298": -157.36,
        "s298": -126.36,
        "charge": 2,
        "ion_type": "simple_cation",
        "source": "thermodynamic literature / NBS-compatible",
        "note": "FeCl2+ standard G and S from published ferric-chloride thermodynamic properties; Criss-Cobble cation treatment.",
    },
    "FeCl2_plus": {
        "display": "FeCl<sub>2</sub><sup>+</sup>",
        "phase": "aqueous ion",
        "kind": "criss_cobble",
        "g298": -298.18,
        "s298": -24.69,
        "charge": 1,
        "ion_type": "simple_cation",
        "source": "thermodynamic literature / NBS-compatible",
        "note": "FeCl2+ thermodynamic row reported with ferric-chloride species data; Criss-Cobble cation treatment.",
    },
    "FeCl3(aq)": {
        "display": "FeCl<sub>3</sub>(aq)",
        "phase": "aqueous neutral",
        "kind": "constant_s",
        "g298": -417.55,
        "s298": 100.0,
        "source": "calibrated provisional row",
        "note": "G298 calibrated to reproduce the 298 K reference log beta; neutral-species S298 is provisional until the scanned NBS row is transcribed.",
    },
    "FeCl4-": {
        "display": "FeCl<sub>4</sub><sup>-</sup>",
        "phase": "aqueous ion",
        "kind": "criss_cobble",
        "g298": -537.93,
        "s298": 200.0,
        "charge": -1,
        "ion_type": "simple_anion",
        "source": "calibrated provisional row",
        "note": "G298 calibrated to reproduce the 298 K reference log beta; S298 is provisional until the scanned NBS row is transcribed.",
    },
}


# Criss-Cobble Table III constants, Eq. 7.
# Units are cal mol^-1 K^-1. The H+ entropy column is needed because tabulated
# ionic entropies use the conventional aqueous-ion scale.
CRISS_COBBLE = {
    "simple_cation": {
        298: {"a": 0.0, "b": 1.000, "h_plus_entropy": -5.0},
        333: {"a": 3.9, "b": 0.955, "h_plus_entropy": -2.5},
        373: {"a": 10.3, "b": 0.876, "h_plus_entropy": 2.0},
        423: {"a": 16.2, "b": 0.792, "h_plus_entropy": 6.5},
        473: {"a": 23.3, "b": 0.711, "h_plus_entropy": 11.1},
    },
    "simple_anion": {
        298: {"a": 0.0, "b": 1.000},
        333: {"a": -5.1, "b": 0.969},
        373: {"a": -13.0, "b": 1.000},
        423: {"a": -21.3, "b": 0.989},
        473: {"a": -30.2, "b": 0.981},
    },
}


# -----------------------------------------------------------------------------
# Speciation calculators
# -----------------------------------------------------------------------------
def _hydrolysis_constants(system):
    constants = [1.0]
    running = 1.0
    for species in system["species"][1:]:
        running *= 10.0 ** (-float(species["step_pK"]))
        constants.append(running)
    return np.array(constants)


def _hydrolysis_distribution(system, H):
    overall = _hydrolysis_constants(system)
    ns = np.array([s["hydrolysis_n"] for s in system["species"]], dtype=float)
    return overall / (H ** ns)


def _free_metal_for_h(system, total_metal, H):
    terms = _hydrolysis_distribution(system, H)
    all_dissolved_free = total_metal / terms.sum()
    solid = system.get("solid")
    if not solid:
        return all_dissolved_free, False

    pkw = system.get("pKw_298", 14.0)
    pH = -np.log10(H)
    OH = 10.0 ** (pH - pkw)
    solid_cap = solid["ksp"] / (OH ** solid["stoich_oh"])
    return min(all_dissolved_free, solid_cap), all_dissolved_free > solid_cap


def _charge_balance_residual(system, total_metal, log_h):
    H = 10.0 ** log_h
    pkw = system.get("pKw_298", 14.0)
    OH = 10.0 ** (-pkw) / H
    terms = _hydrolysis_distribution(system, H)
    free_metal, _ = _free_metal_for_h(system, total_metal, H)
    charges = np.array(
        [system["charge"] - s["hydrolysis_n"] for s in system["species"]],
        dtype=float,
    )
    aqueous_charge = free_metal * float(np.dot(charges, terms))
    spectator_anion = system["charge"] * total_metal
    return aqueous_charge + H - spectator_anion - OH


def _solve_unadjusted_ph(system, total_metal):
    grid = np.linspace(-14.0, 1.0, 600)
    values = [_charge_balance_residual(system, total_metal, x) for x in grid]
    brackets = []
    for i in range(len(grid) - 1):
        if values[i] == 0:
            return -grid[i]
        if values[i] * values[i + 1] < 0:
            brackets.append((grid[i], grid[i + 1]))

    if not brackets:
        return None

    # Pick the most acidic physically relevant root when precipitation can
    # acidify the spectator-anion solution; otherwise there is usually one root.
    lo, hi = max(brackets, key=lambda b: b[0])
    flo = _charge_balance_residual(system, total_metal, lo)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fmid = _charge_balance_residual(system, total_metal, mid)
        if flo * fmid <= 0:
            hi = mid
        else:
            lo = mid
            flo = fmid
    return -0.5 * (lo + hi)


def _first_hydrolysis_residual(pK1, total_metal, log_h, pkw=14.0):
    h = 10.0 ** log_h
    kw = 10.0 ** (-pkw)
    ka = 10.0 ** (-pK1)
    hydrolyzed = total_metal * ka / (h + ka)
    return h - hydrolyzed - kw / h


def _solve_first_hydrolysis_ph(pK1, total_metal, pkw=14.0):
    grid = np.linspace(-14.0, 1.0, 600)
    values = [_first_hydrolysis_residual(pK1, total_metal, x, pkw) for x in grid]
    brackets = []
    for i in range(len(grid) - 1):
        if values[i] == 0:
            return -grid[i]
        if values[i] * values[i + 1] < 0:
            brackets.append((grid[i], grid[i + 1]))

    if not brackets:
        return None

    lo, hi = max(brackets, key=lambda b: b[0])
    flo = _first_hydrolysis_residual(pK1, total_metal, lo, pkw)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fmid = _first_hydrolysis_residual(pK1, total_metal, mid, pkw)
        if flo * fmid <= 0:
            hi = mid
        else:
            lo = mid
            flo = fmid
    return -0.5 * (lo + hi)


def _first_hydrolysis_table(system):
    concentrations = [1e-6, 1e-3]
    rows = []
    for entry in system["species"]:
        pK1 = float(entry["pK1"])
        ka = 10.0 ** (-pK1)
        row = {
            "metal": entry["name"],
            "reaction": (
                f"{entry['name']} + H<sub>2</sub>O &hArr; "
                f"{entry['product']} + H<sup>+</sup>"
            ),
            "pK1": pK1,
            "highlight": {},
        }
        for total_metal in concentrations:
            ph = _solve_first_hydrolysis_ph(pK1, total_metal)
            sqrt_ck1 = np.sqrt(total_metal * ka)
            highlight = bool(sqrt_ck1 > 1e-7)
            if ph is None:
                row[f"ph_{total_metal:g}"] = ""
                row[f"sqrt_ck1_{total_metal:g}"] = sqrt_ck1
                row["highlight"][f"ph_{total_metal:g}"] = highlight
                row["highlight"][f"sqrt_ck1_{total_metal:g}"] = highlight
                continue
            row[f"ph_{total_metal:g}"] = ph
            row[f"sqrt_ck1_{total_metal:g}"] = sqrt_ck1
            row["highlight"][f"ph_{total_metal:g}"] = highlight
            row["highlight"][f"sqrt_ck1_{total_metal:g}"] = highlight
        rows.append(row)

    return {
        "plot_type": "hydrolysis_summary_table",
        "rows": rows,
        "columns": [
            {"key": "metal", "label": "Metal"},
            {"key": "reaction", "label": "First hydrolysis reaction"},
            {"key": "pK1", "label": "pK<sub>1</sub>"},
            {"key": "ph_1e-06", "label": "pH at C = 1e-6 M"},
            {"key": "sqrt_ck1_1e-06", "label": "(CK<sub>1</sub>)<sup>1/2</sup> at C = 1e-6 M"},
            {"key": "ph_0.001", "label": "pH at C = 1e-3 M"},
            {"key": "sqrt_ck1_0.001", "label": "(CK<sub>1</sub>)<sup>1/2</sup> at C = 1e-3 M"},
        ],
        "info": (
            "For the first hydrolysis step alone, charge balance reduces to "
            "[H<sup>+</sup>] = [MOH<sup>(z-1)+</sup>] + [OH<sup>-</sup>], with "
            "K<sub>1</sub> = [MOH<sup>(z-1)+</sup>][H<sup>+</sup>]/[M<sup>z+</sup>]. "
            "When water autoionization is negligible and hydrolysis is small, "
            "[H<sup>+</sup>] &asymp; [MOH<sup>(z-1)+</sup>] &asymp; "
            "(CK<sub>1</sub>)<sup>1/2</sup>."
        ),
        "warning": (
            "Highlighted cells indicate (CK<sub>1</sub>)<sup>1/2</sup> &gt; 10<sup>-7</sup> M, "
            "where first hydrolysis is expected to shift pH below neutral. The square-root rule "
            "is an approximation: it overpredicts acidity for very weak hydrolysis near pH 7 and "
            "also breaks down when the hydrolyzed fraction is no longer small."
        ),
        "x_label": "",
    }


def _metal_hydrolysis_speciation(system, total_metal):
    """Dilute metal hydrolysis fractions vs pH with optional hydroxide solid."""
    pH_lo, pH_hi = system["x_range"]
    pH = np.linspace(pH_lo, pH_hi, 400)
    H = 10.0 ** (-pH)

    terms = np.array([_hydrolysis_distribution(system, h) for h in H])
    free_values = []
    solid_persists = []
    for h in H:
        free_metal, solid_here = _free_metal_for_h(system, total_metal, h)
        free_values.append(free_metal)
        solid_persists.append(solid_here)
    free_values = np.array(free_values)
    solid_persists = np.array(solid_persists, dtype=bool)

    aqueous_conc = terms * free_values[:, None]
    solid_conc = np.maximum(total_metal - aqueous_conc.sum(axis=1), 0.0)
    aqueous_fractions = aqueous_conc / total_metal

    traces = []
    if system.get("solid"):
        traces.append({
            "x": pH.tolist(),
            "y": (solid_conc / total_metal).tolist(),
            "name": system["solid"]["name"],
        })
    for i, species in enumerate(system["species"]):
        traces.append({
            "x": pH.tolist(),
            "y": aqueous_fractions[:, i].tolist(),
            "name": species["name"],
        })

    solution_pH = _solve_unadjusted_ph(system, total_metal)
    if solution_pH is not None and pH_lo <= solution_pH <= pH_hi:
        traces.append({
            "x": [solution_pH, solution_pH],
            "y": [0, 1],
            "name": f"unadjusted pH = {solution_pH:.2f}",
            "line": {"color": "#111", "dash": "dash", "width": 2},
        })

    solid_indices = np.where(solid_persists)[0]
    solid_note = ""
    if system.get("solid"):
        solid_note = (
            f" {system['solid']['name']} is present above about pH {pH[solid_indices[0]]:.1f} "
            f"at total {system['metal']} = {total_metal:.2e} M."
            if solid_indices.size
            else f" No {system['solid']['name']} appears over this pH range at this total metal."
        )

    pH_note = (
        f" Charge balance for the unadjusted {system['metal']} salt solution gives pH "
        f"{solution_pH:.2f} at total metal = {total_metal:.2e} M."
        if solution_pH is not None
        else " Charge balance did not find a pH root in the search range."
    )

    formulas = []
    for species in system["species"][1:]:
        n = species["hydrolysis_n"]
        formulas.append(
            f"{species['name']}/{system['species'][0]['name']} term = "
            f"&beta;<sub>{n}</sub>/[H<sup>+</sup>]<sup>{n}</sup>"
        )
    info = "Dilute hydrolysis model: " + "; ".join(formulas) + "." + solid_note + pH_note

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": None,
        "info": info,
    }


def _acid_base_speciation(system):
    """Monoprotic acid-base distribution vs imposed pH."""
    pH_lo, pH_hi = system["x_range"]
    pH = np.linspace(pH_lo, pH_hi, 400)
    pKa = float(system["pKa"])
    base_over_acid = 10.0 ** (pH - pKa)
    acid_fraction = 1.0 / (1.0 + base_over_acid)
    base_fraction = base_over_acid / (1.0 + base_over_acid)

    return {
        "traces": [
            {
                "x": pH.tolist(),
                "y": acid_fraction.tolist(),
                "name": system["acid"],
            },
            {
                "x": pH.tolist(),
                "y": base_fraction.tolist(),
                "name": system["base"],
            },
            {
                "x": [pKa, pKa],
                "y": [0, 1],
                "name": f"pK<sub>a</sub> = {pKa:.1f}",
                "line": {"color": "#111", "dash": "dash", "width": 2},
            },
        ],
        "x_label": system["x_label"],
        "warning": None,
        "info": (
            f"Henderson-Hasselbalch form: [CN<sup>-</sup>]/[HCN] = "
            f"10<sup>pH - {pKa:.1f}</sup>. Total cyanide concentration scales the "
            "absolute concentrations but not the fractions when pH is fixed."
        ),
    }


def _sulfuric_fractions_from_h(system, h):
    k_so4_h = 10.0 ** float(system["log_k_so4_h"])
    k_hso4_h = 10.0 ** float(system["log_k_hso4_h"])
    sulfate = 1.0
    bisulfate = k_so4_h * h
    molecular = k_so4_h * k_hso4_h * h * h
    denom = sulfate + bisulfate + molecular
    return molecular / denom, bisulfate / denom, sulfate / denom


def _sulfuric_charge_residual(system, total_acid, log_h):
    h = 10.0 ** log_h
    oh = 1e-14 / h
    alpha_h2so4, alpha_hso4, alpha_so4 = _sulfuric_fractions_from_h(system, h)
    negative_charge = total_acid * (alpha_hso4 + 2.0 * alpha_so4)
    return h - oh - negative_charge


def _solve_sulfuric_h(system, total_acid):
    grid = np.linspace(-14.0, 1.0, 700)
    values = [_sulfuric_charge_residual(system, total_acid, x) for x in grid]
    brackets = []
    for i in range(len(grid) - 1):
        if values[i] == 0:
            return 10.0 ** grid[i]
        if values[i] * values[i + 1] < 0:
            brackets.append((grid[i], grid[i + 1]))

    if not brackets:
        return None

    lo, hi = max(brackets, key=lambda b: b[0])
    flo = _sulfuric_charge_residual(system, total_acid, lo)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fmid = _sulfuric_charge_residual(system, total_acid, mid)
        if flo * fmid <= 0:
            hi = mid
        else:
            lo = mid
            flo = fmid
    return 10.0 ** (0.5 * (lo + hi))


def _sulfuric_total_acid_at_ph(system, ph):
    h = 10.0 ** (-ph)
    oh = 1e-14 / h
    _, alpha_hso4, alpha_so4 = _sulfuric_fractions_from_h(system, h)
    charge_per_total = alpha_hso4 + 2.0 * alpha_so4
    if charge_per_total <= 0:
        return None
    return (h - oh) / charge_per_total


def _sulfuric_acid_speciation(system, balance_view="hydrogen"):
    log_c_lo, log_c_hi = system["x_range"]
    total_acid = 10.0 ** np.linspace(log_c_lo, log_c_hi, 400)
    fractions = []
    ph_values = []
    free_h_fraction = []
    for c_total in total_acid:
        h = _solve_sulfuric_h(system, c_total)
        if h is None:
            fractions.append((np.nan, np.nan, np.nan))
            ph_values.append(np.nan)
            free_h_fraction.append(np.nan)
            continue
        fractions.append(_sulfuric_fractions_from_h(system, h))
        ph_values.append(-np.log10(h))
        free_h_fraction.append(h / (2.0 * c_total))
    fractions = np.array(fractions)
    ph_values = np.array(ph_values)
    free_h_fraction = np.array(free_h_fraction)

    if balance_view not in {"hydrogen", "sulfate"}:
        balance_view = "hydrogen"

    if balance_view == "sulfate":
        plotted_traces = [
            {
                "x": total_acid.tolist(),
                "y": fractions[:, 0].tolist(),
                "name": "H<sub>2</sub>SO<sub>4</sub>(aq)",
            },
            {
                "x": total_acid.tolist(),
                "y": fractions[:, 1].tolist(),
                "name": "HSO<sub>4</sub><sup>-</sup>",
            },
            {
                "x": total_acid.tolist(),
                "y": fractions[:, 2].tolist(),
                "name": "SO<sub>4</sub><sup>2-</sup>",
            },
        ]
        y_label = "Fraction of total analytical H<sub>2</sub>SO<sub>4</sub>"
        balance_note = (
            "Sulfate balance view: [H<sub>2</sub>SO<sub>4</sub>]/C, "
            "[HSO<sub>4</sub><sup>-</sup>]/C, and [SO<sub>4</sub><sup>2-</sup>]/C "
            "sum to one."
        )
    else:
        h2so4_bound_h = fractions[:, 0]
        hso4_bound_h = 0.5 * fractions[:, 1]
        plotted_traces = [
            {
                "x": total_acid.tolist(),
                "y": h2so4_bound_h.tolist(),
                "name": "H bound in H<sub>2</sub>SO<sub>4</sub>(aq)",
            },
            {
                "x": total_acid.tolist(),
                "y": hso4_bound_h.tolist(),
                "name": "H bound in HSO<sub>4</sub><sup>-</sup>",
            },
            {
                "x": total_acid.tolist(),
                "y": free_h_fraction.tolist(),
                "name": "free H<sup>+</sup>",
            },
        ]
        y_label = system["y_label"]
        balance_note = (
            "Hydrogen inventory view: H in H<sub>2</sub>SO<sub>4</sub> contributes "
            "2[H<sub>2</sub>SO<sub>4</sub>]/2C, H in HSO<sub>4</sub><sup>-</sup> "
            "contributes [HSO<sub>4</sub><sup>-</sup>]/2C, and free acid contributes "
            "[H<sup>+</sup>]/2C."
        )

    plotted_traces.append({
        "x": total_acid.tolist(),
        "y": ph_values.tolist(),
        "name": "pH",
        "line": {"color": "#111", "dash": "dash", "width": 2},
        "yaxis": "y2",
    })

    pH_markers = []
    for target_c in [1e-4, 1e-3, 1.0]:
        index = int(np.argmin(np.abs(total_acid - target_c)))
        pH_markers.append(f"pH({target_c:.0e} M) = {ph_values[index]:.2f}")
    bisulfate_sulfate_ph = float(system["log_k_so4_h"])
    bisulfate_sulfate_c = _sulfuric_total_acid_at_ph(system, bisulfate_sulfate_ph)
    if bisulfate_sulfate_c is not None and total_acid.min() <= bisulfate_sulfate_c <= total_acid.max():
        plotted_traces.append({
            "x": [bisulfate_sulfate_c, bisulfate_sulfate_c],
            "y": [1e-4, 1.0],
            "name": (
                f"pH = {bisulfate_sulfate_ph:.2f}: "
                "[HSO<sub>4</sub><sup>-</sup>] = [SO<sub>4</sub><sup>2-</sup>]"
            ),
            "line": {"color": "#666", "dash": "dot", "width": 2},
        })

    return {
        "traces": plotted_traces,
        "x_label": system["x_label"],
        "y_label": y_label,
        "y2_label": "pH",
        "y2_range": [-0.2, 4.0],
        "x_log": True,
        "x_range": system["x_range"],
        "y_log": True,
        "y_range": [-4, 0],
        "warning": (
            "Ideal activities are assumed. Concentrated sulfuric acid is far outside the "
            "range where concentration-based equilibrium constants are quantitatively reliable."
        ),
        "info": (
            "The Sill&eacute;n and Martell constants are association constants. Written as acid dissociations, "
            "H<sub>2</sub>SO<sub>4</sub>(aq) &hArr; HSO<sub>4</sub><sup>-</sup> + "
            "H<sup>+</sup> has log K &asymp; 3, and HSO<sub>4</sub><sup>-</sup> &hArr; "
            "SO<sub>4</sub><sup>2-</sup> + H<sup>+</sup> has pK<sub>a</sub> = 1.98. "
            f"{balance_note} "
            f"The dotted vertical reference marks pH = {bisulfate_sulfate_ph:.2f}, where "
            "[HSO<sub>4</sub><sup>-</sup>] = [SO<sub>4</sub><sup>2-</sup>]. "
            + "; ".join(pH_markers)
            + "."
        ),
    }


def _ml_log_speciation(system, total_metal):
    """Standard alpha_n calculation, fraction vs. log[L]."""
    x_lo, x_hi = system["x_range"]
    log_L = np.linspace(x_lo, x_hi, 400)
    L = 10.0 ** log_L

    species = system["species"]
    betas = np.array([10.0 ** s["log_beta"] for s in species])
    ns = np.array([s["n"] for s in species])

    # alpha_n = beta_n * L^n / sum
    # broadcast: betas (S,) * L^ns (S, X)
    L_to_n = np.power.outer(L, ns)            # shape (X, S)
    terms = L_to_n * betas                    # shape (X, S)
    denom = terms.sum(axis=1)                 # shape (X,)
    alpha = (terms.T / denom).T               # shape (X, S)

    traces = []
    for i, s in enumerate(species):
        traces.append({
            "x": log_L.tolist(),
            "y": alpha[:, i].tolist(),
            "name": s["name"],
        })

    # Approximation check: total metal * max_cn vs. min free [L]
    max_cn = system["max_cn"]
    min_L = L.min()
    approx_ok = (total_metal * max_cn) < (0.1 * min_L)
    warning = None
    if not approx_ok:
        warning = (
            f"Excess-ligand approximation may fail at low ligand concentrations: "
            f"total metal &times; CN<sub>max</sub> = {total_metal*max_cn:.2e} M, "
            f"minimum free [L] on plot = {min_L:.2e} M. "
            "Free-ligand mass balance would need to be solved self-consistently."
        )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": warning,
    }


def _ml_total_ligand_speciation(system, total_metal):
    """Standard alpha calculation plotted against total ligand concentration."""
    x_lo, x_hi = system["x_range"]
    log_l_total = np.linspace(x_lo, x_hi, 400)
    l_total = 10.0 ** log_l_total

    species = system["species"]
    betas = np.array([10.0 ** s["log_beta"] for s in species])
    ns = np.array([s["n"] for s in species])

    def bound_ligand_at_free_l(free_l):
        terms = betas * (free_l ** ns)
        alpha = terms / terms.sum()
        return total_metal * float(np.dot(ns, alpha)), alpha

    free_l_values = []
    alpha_values = []
    for total_l in l_total:
        lo = 0.0
        hi = total_l
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            bound_l, _ = bound_ligand_at_free_l(mid)
            balance = mid + bound_l - total_l
            if balance > 0:
                hi = mid
            else:
                lo = mid
        free_l = 0.5 * (lo + hi)
        _, alpha = bound_ligand_at_free_l(free_l)
        free_l_values.append(free_l)
        alpha_values.append(alpha)

    alpha_matrix = np.array(alpha_values)
    traces = []
    for i, s in enumerate(species):
        traces.append({
            "x": log_l_total.tolist(),
            "y": alpha_matrix[:, i].tolist(),
            "name": s["name"],
        })

    info = (
        "X-axis is total chloride. Free chloride is solved at each point from "
        "[Cl]<sub>T</sub> = [Cl]<sub>free</sub> + total metal &times; "
        "&Sigma; n&alpha;<sub>n</sub>."
    )

    return {
        "traces": traces,
        "x_label": "log total [Cl<sup>-</sup>] (M)",
        "warning": None,
        "info": info,
    }


def _pb_cl_solubility(system, total_metal):
    """Pb-Cl distribution with a PbCl2(s) saturation cap."""
    log_c_lo, log_c_hi = system["x_range"]
    free_cl_values = 10.0 ** np.linspace(log_c_lo, log_c_hi, 400)

    species = system["species"]
    betas = np.array([10.0 ** s["log_beta"] for s in species])
    ns = np.array([s["n"] for s in species], dtype=float)
    ksp = float(system["ksp_pbcl2"])

    species_values = []
    solid_values = []
    dissolved_values = []
    for free_cl in free_cl_values:
        factors = betas * (free_cl ** ns)
        denominator = factors.sum()
        pb2_all_dissolved = total_metal / denominator
        pb2_sat = ksp / (free_cl ** 2)

        if pb2_all_dissolved <= pb2_sat:
            aqueous = pb2_all_dissolved * factors
            solid_pb = 0.0
        else:
            aqueous = pb2_sat * factors
            solid_pb = max(total_metal - float(aqueous.sum()), 0.0)

        dissolved_values.append(float(aqueous.sum()))
        solid_values.append(solid_pb)
        species_values.append(aqueous.tolist())

    solid_values = np.array(solid_values)
    dissolved_values = np.array(dissolved_values)
    species_matrix = np.array(species_values)
    fraction_matrix = species_matrix / total_metal
    solid_fraction = solid_values / total_metal
    customdata = np.column_stack([
        free_cl_values,
        np.full_like(free_cl_values, total_metal),
        dissolved_values,
        solid_values,
        species_matrix,
    ]).tolist()
    hovertemplate = (
        "Free [Cl<sup>-</sup>] = %{x:.3e} M<br>"
        "Fraction of total Pb = %{y:.3f}<br>"
        "Total Pb = %{customdata[1]:.3e} M<br>"
        "Total dissolved Pb = %{customdata[2]:.3e} M<br>"
        "PbCl<sub>2</sub>(s), as Pb = %{customdata[3]:.3e} M<br>"
        "[Pb<sup>2+</sup>] = %{customdata[4]:.3e} M<br>"
        "[PbCl<sup>+</sup>] = %{customdata[5]:.3e} M<br>"
        "[PbCl<sub>2</sub>(aq)] = %{customdata[6]:.3e} M<br>"
        "[PbCl<sub>3</sub><sup>-</sup>] = %{customdata[7]:.3e} M<br>"
        "[PbCl<sub>4</sub><sup>2-</sup>] = %{customdata[8]:.3e} M"
        "<extra>%{fullData.name}</extra>"
    )

    traces = []
    for i, s in enumerate(species):
        traces.append({
            "x": free_cl_values.tolist(),
            "y": fraction_matrix[:, i].tolist(),
            "name": s["name"],
            "customdata": customdata,
            "hovertemplate": hovertemplate,
        })
    traces.append({
        "x": free_cl_values.tolist(),
        "y": solid_fraction.tolist(),
        "name": "PbCl<sub>2</sub>(s)",
        "line": {"color": "#111", "width": 3, "dash": "dash"},
        "customdata": customdata,
        "hovertemplate": hovertemplate,
    })

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "y_label": system["y_label"],
        "x_log": True,
        "x_range": system["x_range"],
        "hovermode": "x unified",
        "warning": (
            "Ideal activities are assumed. The x-axis is imposed free chloride. Total chloride "
            "is not solved in this view."
        ),
        "info": (
            "For each free chloride value, the all-dissolved Pb distribution is calculated first. "
            "If [Pb<sup>2+</sup>][Cl<sup>-</sup>]<sup>2</sup> exceeds K<sub>sp</sub>, "
            "[Pb<sup>2+</sup>] is capped at K<sub>sp</sub>/[Cl<sup>-</sup>]<sup>2</sup>, "
            "aqueous complexes are recalculated, and the remaining Pb is assigned to "
            "PbCl<sub>2</sub>(s)."
        ),
    }


MEISSNER_IONS = {
    "H": {"label": "H<sup>+</sup>", "charge": 1},
    "Na": {"label": "Na<sup>+</sup>", "charge": 1},
    "K": {"label": "K<sup>+</sup>", "charge": 1},
    "NH4": {"label": "NH<sub>4</sub><sup>+</sup>", "charge": 1},
    "Mg": {"label": "Mg<sup>2+</sup>", "charge": 2},
    "Ni": {"label": "Ni<sup>2+</sup>", "charge": 2},
    "Ca": {"label": "Ca<sup>2+</sup>", "charge": 2},
    "Cu": {"label": "Cu<sup>2+</sup>", "charge": 2},
    "Al": {"label": "Al<sup>3+</sup>", "charge": 3},
    "Pb": {"label": "Pb<sup>2+</sup>", "charge": 2},
    "Cl": {"label": "Cl<sup>-</sup>", "charge": -1},
    "NO3": {"label": "NO<sub>3</sub><sup>-</sup>", "charge": -1},
    "OH": {"label": "OH<sup>-</sup>", "charge": -1},
    "SO4": {"label": "SO<sub>4</sub><sup>2-</sup>", "charge": -2},
    "CO3": {"label": "CO<sub>3</sub><sup>2-</sup>", "charge": -2},
    "HCO3": {"label": "HCO<sub>3</sub><sup>-</sup>", "charge": -1},
    "H2PO4": {"label": "H<sub>2</sub>PO<sub>4</sub><sup>-</sup>", "charge": -1},
}

MEISSNER_ELECTROLYTES = {
    "NaCl": {"label": "NaCl", "cation": "Na", "anion": "Cl", "nu_c": 1, "nu_a": 1, "q25": 2.23},
    "KCl": {"label": "KCl", "cation": "K", "anion": "Cl", "nu_c": 1, "nu_a": 1, "q25": 0.91},
    "MgCl2": {"label": "MgCl<sub>2</sub>", "cation": "Mg", "anion": "Cl", "nu_c": 1, "nu_a": 2, "q25": 2.90},
    "NiCl2": {"label": "NiCl<sub>2</sub>", "cation": "Ni", "anion": "Cl", "nu_c": 1, "nu_a": 2, "q25": 2.328992320406308},
    "HCl": {"label": "HCl", "cation": "H", "anion": "Cl", "nu_c": 1, "nu_a": 1, "q25": 6.69},
    "Na2SO4": {"label": "Na<sub>2</sub>SO<sub>4</sub>", "cation": "Na", "anion": "SO4", "nu_c": 2, "nu_a": 1, "q25": -1.94},
    "K2SO4": {"label": "K<sub>2</sub>SO<sub>4</sub>", "cation": "K", "anion": "SO4", "nu_c": 2, "nu_a": 1, "q25": -0.25},
    "MgSO4": {"label": "MgSO<sub>4</sub>", "cation": "Mg", "anion": "SO4", "nu_c": 1, "nu_a": 1, "q25": 0.15},
    "Al2SO43": {"label": "Al<sub>2</sub>(SO<sub>4</sub>)<sub>3</sub>", "cation": "Al", "anion": "SO4", "nu_c": 2, "nu_a": 3, "q25": 0.36},
    "CuSO4": {"label": "CuSO<sub>4</sub>", "cation": "Cu", "anion": "SO4", "nu_c": 1, "nu_a": 1, "q25": 0.00},
    "NaNO3": {"label": "NaNO<sub>3</sub>", "cation": "Na", "anion": "NO3", "nu_c": 1, "nu_a": 1, "q25": -0.39},
    "KNO3": {"label": "KNO<sub>3</sub>", "cation": "K", "anion": "NO3", "nu_c": 1, "nu_a": 1, "q25": -2.33},
    "NH4NO3": {"label": "NH<sub>4</sub>NO<sub>3</sub>", "cation": "NH4", "anion": "NO3", "nu_c": 1, "nu_a": 1, "q25": -1.15},
    "PbNO32": {"label": "Pb(NO<sub>3</sub>)<sub>2</sub>", "cation": "Pb", "anion": "NO3", "nu_c": 1, "nu_a": 2, "q25": -1.00},
    "NaOH": {"label": "NaOH", "cation": "Na", "anion": "OH", "nu_c": 1, "nu_a": 1, "q25": 3.00},
    "Na2CO3": {"label": "Na<sub>2</sub>CO<sub>3</sub>", "cation": "Na", "anion": "CO3", "nu_c": 2, "nu_a": 1, "q25": 0.20},
    "NaHCO3": {"label": "NaHCO<sub>3</sub>", "cation": "Na", "anion": "HCO3", "nu_c": 1, "nu_a": 1, "q25": 0.63},
    "KH2PO4": {"label": "KH<sub>2</sub>PO<sub>4</sub>", "cation": "K", "anion": "H2PO4", "nu_c": 1, "nu_a": 1, "q25": -2.50},
}

MEISSNER_Q25 = {
    (v["cation"], v["anion"]): v["q25"]
    for v in MEISSNER_ELECTROLYTES.values()
}
MEISSNER_Q25.update({
    ("Ca", "SO4"): 0.50,
    ("Ca", "Cl"): 2.40,
})


def _meissner_q_at_temp(q25, temp_c, zprod):
    """Equation 5 temperature shift for q."""
    return q25 * (1.0 - 0.0027 * (temp_c - 25.0) / zprod)


def _meissner_gamma_reduced(ionic_strength, q_value):
    """Meissner equation 4 reduced activity coefficient."""
    if ionic_strength <= 0:
        return 1.0
    sqrt_i = np.sqrt(ionic_strength)
    b_value = 0.75 - 0.065 * q_value
    c_value = 1.0 + 0.055 * q_value * np.exp(-0.023 * ionic_strength ** 3)
    log_gamma_star = -0.5107 * sqrt_i / (1.0 + c_value * sqrt_i)
    gamma_star = 10.0 ** log_gamma_star
    return (1.0 + b_value * (1.0 + 0.1 * ionic_strength) ** q_value - b_value) * gamma_star


def _meissner_pure_water_activity(ionic_strength, q_value, zprod):
    """Numerical form of the paper's Gibbs-Duhem water-activity integral."""
    if ionic_strength <= 0:
        return 1.0
    xs = np.linspace(0.0, ionic_strength, 600)
    gammas = np.array([_meissner_gamma_reduced(float(x), q_value) for x in xs])
    ln_gammas = np.log(np.clip(gammas, 1e-30, None))
    integral_ln = np.trapz(ln_gammas, xs)
    integral = ionic_strength * ln_gammas[-1] - integral_ln
    ln_aw = -(2.0 / zprod) * (ionic_strength + integral) / 55.5
    return float(np.exp(ln_aw))


def _meissner_table(selected, temp_c=25.0):
    active = [
        item for item in selected
        if item["salt"] in MEISSNER_ELECTROLYTES and item["molality"] > 0
    ]
    if not active:
        active = [{"salt": "NaCl", "molality": 1.0}]

    ion_molalities = {}
    salt_rows = []
    warnings = []
    for item in active[:3]:
        salt = MEISSNER_ELECTROLYTES[item["salt"]]
        molality = float(item["molality"])
        cation = salt["cation"]
        anion = salt["anion"]
        ion_molalities[cation] = ion_molalities.get(cation, 0.0) + salt["nu_c"] * molality
        ion_molalities[anion] = ion_molalities.get(anion, 0.0) + salt["nu_a"] * molality
        salt_rows.append({**salt, "id": item["salt"], "molality": molality})

    ion_strengths = {}
    for ion, molality in ion_molalities.items():
        if ion not in MEISSNER_IONS:
            warnings.append(f"No ion metadata is embedded for {ion}; omitted from ionic strength.")
            continue
        charge = abs(MEISSNER_IONS[ion]["charge"])
        ion_strengths[ion] = 0.5 * molality * charge ** 2
    total_i = sum(ion_strengths.values())

    temp_c = min(max(float(temp_c), 25.0), 120.0)

    def q_pair(cation, anion):
        q25 = MEISSNER_Q25.get((cation, anion))
        if q25 is None:
            return None
        zprod = abs(MEISSNER_IONS[cation]["charge"] * MEISSNER_IONS[anion]["charge"])
        return _meissner_q_at_temp(q25, temp_c, zprod)

    rows = []

    def compute_rows(rows_to_compute):
        local_ion_molalities = {}
        for salt_row in rows_to_compute:
            local_ion_molalities[salt_row["cation"]] = (
                local_ion_molalities.get(salt_row["cation"], 0.0)
                + salt_row["nu_c"] * salt_row["molality"]
            )
            local_ion_molalities[salt_row["anion"]] = (
                local_ion_molalities.get(salt_row["anion"], 0.0)
                + salt_row["nu_a"] * salt_row["molality"]
            )
        local_ion_strengths = {}
        for ion, molality in local_ion_molalities.items():
            charge = abs(MEISSNER_IONS[ion]["charge"])
            local_ion_strengths[ion] = 0.5 * molality * charge ** 2
        local_total_i = sum(local_ion_strengths.values())
        local_cations = sorted({salt_row["cation"] for salt_row in rows_to_compute})
        local_anions = sorted({salt_row["anion"] for salt_row in rows_to_compute})

        def v_pair(cation, anion):
            z_cation = abs(MEISSNER_IONS[cation]["charge"])
            z_anion = abs(MEISSNER_IONS[anion]["charge"])
            return 0.5 * (z_cation + z_anion) ** 2 / (z_cation * z_anion)

        def local_log_gamma_mix(cation, anion):
            if local_total_i <= 0:
                return 0.0, []
            missing = []
            z_cation = abs(MEISSNER_IONS[cation]["charge"])
            z_anion = abs(MEISSNER_IONS[anion]["charge"])
            denominator = (z_cation + z_anion) * local_total_i
            log_gamma_sum = 0.0

            for other_cation in local_cations:
                q = q_pair(other_cation, anion)
                if q is None:
                    missing.append(f"{other_cation}-{anion}")
                else:
                    gamma_o = _meissner_gamma_reduced(local_total_i, q)
                    log_gamma_sum += (
                        z_anion
                        * local_ion_strengths.get(other_cation, 0.0)
                        * v_pair(other_cation, anion)
                        * np.log10(gamma_o)
                    )
            for other_anion in local_anions:
                q = q_pair(cation, other_anion)
                if q is None:
                    missing.append(f"{cation}-{other_anion}")
                else:
                    gamma_o = _meissner_gamma_reduced(local_total_i, q)
                    log_gamma_sum += (
                        z_cation
                        * local_ion_strengths.get(other_anion, 0.0)
                        * v_pair(cation, other_anion)
                        * np.log10(gamma_o)
                    )
            if missing:
                return None, missing
            return log_gamma_sum / denominator, []

        def local_water_activity():
            if local_total_i <= 0:
                return 1.0, []
            missing = []
            sum_cation_i = sum(local_ion_strengths.get(cation, 0.0) for cation in local_cations)
            sum_anion_i = sum(local_ion_strengths.get(anion, 0.0) for anion in local_anions)
            if sum_cation_i <= 0 or sum_anion_i <= 0:
                return 1.0, []

            log_aw_sum = 0.0
            r_sum = 0.0
            for cation in local_cations:
                z_cation = abs(MEISSNER_IONS[cation]["charge"])
                i_cation = local_ion_strengths.get(cation, 0.0)
                for anion in local_anions:
                    z_anion = abs(MEISSNER_IONS[anion]["charge"])
                    i_anion = local_ion_strengths.get(anion, 0.0)
                    q = q_pair(cation, anion)
                    if q is None:
                        missing.append(f"{cation}-{anion}")
                        continue
                    v_ij = v_pair(cation, anion)
                    w_ij = 2.0 * v_ij * i_cation * i_anion / (local_total_i ** 2)
                    zprod = z_cation * z_anion
                    water_a_hyp = _meissner_pure_water_activity(local_total_i, q, zprod)
                    log_aw_sum += w_ij * np.log10(max(water_a_hyp, 1e-30))
                    r_sum += w_ij * i_cation * i_anion / zprod

            r_value = 0.0156 * (
                local_total_i * r_sum / (sum_cation_i * sum_anion_i)
                - sum(
                    local_ion_strengths.get(cation, 0.0)
                    / abs(MEISSNER_IONS[cation]["charge"]) ** 2
                    for cation in local_cations
                )
                - sum(
                    local_ion_strengths.get(anion, 0.0)
                    / abs(MEISSNER_IONS[anion]["charge"]) ** 2
                    for anion in local_anions
                )
            )
            return 10.0 ** (log_aw_sum + r_value), missing

        computed = []
        for salt_row in rows_to_compute:
            cation = salt_row["cation"]
            anion = salt_row["anion"]
            zprod = abs(MEISSNER_IONS[cation]["charge"] * MEISSNER_IONS[anion]["charge"])
            log_gamma_reduced, missing = local_log_gamma_mix(cation, anion)
            if missing:
                computed.append({
                    "salt": salt_row["label"],
                    "molality": salt_row["molality"],
                    "ionic_strength": local_total_i,
                    "method": "missing q",
                    "gamma_reduced": None,
                    "gamma_mean": None,
                    "mean_salt_activity": None,
                    "salt_activity": None,
                    "status": "missing q",
                    "missing": missing,
                })
                continue

            gamma_reduced = 10.0 ** log_gamma_reduced
            gamma_mean = gamma_reduced ** zprod
            cation_m = local_ion_molalities.get(cation, 0.0)
            anion_m = local_ion_molalities.get(anion, 0.0)
            nu_total = salt_row["nu_c"] + salt_row["nu_a"]
            stoich_molality_product = (
                (cation_m ** salt_row["nu_c"])
                * (anion_m ** salt_row["nu_a"])
            )
            mean_salt_activity = (stoich_molality_product ** (1.0 / nu_total)) * gamma_mean
            salt_activity_without_water = stoich_molality_product * (gamma_mean ** nu_total)
            computed.append({
                "salt": salt_row["label"],
                "molality": salt_row["molality"],
                "ionic_strength": local_total_i,
                "method": "log Γ",
                "gamma_reduced": gamma_reduced,
                "gamma_mean": gamma_mean,
                "mean_salt_activity": mean_salt_activity,
                "salt_activity": salt_activity_without_water,
                "status": "ok",
                "missing": [],
            })
        local_water_activity, water_missing = local_water_activity()
        for missing_pair in water_missing:
            for row in computed:
                if row["status"] == "ok":
                    row.setdefault("water_missing", []).append(missing_pair)
        return computed, local_water_activity, local_total_i

    computed_rows, water_activity, total_i = compute_rows(salt_rows)
    for row in computed_rows:
        if row.get("missing"):
            warnings.append(
                f"{row['salt']}: missing q constants for cross-pair(s) "
                + ", ".join(sorted(set(row["missing"])))
                + ". Results for this row are omitted."
            )
        rows.append({k: v for k, v in row.items() if k not in {"missing"}})

    def salt_row(salt_id, molality):
        return {**MEISSNER_ELECTROLYTES[salt_id], "id": salt_id, "molality": molality}

    calibration_rows = []
    calibration_cases = [
        ("1.5 m NiCl<sub>2</sub>", [salt_row("NiCl2", 1.5)], {
            "NiCl<sub>2</sub>": {"gamma_mean": 0.684, "mean_salt_activity": 1.63},
        }),
        ("6.0 m HCl", [salt_row("HCl", 6.0)], {
            "HCl": {"gamma_mean": 3.475, "mean_salt_activity": 20.85},
        }),
        ("1.5 m NiCl<sub>2</sub> + 6.0 m HCl", [salt_row("NiCl2", 1.5), salt_row("HCl", 6.0)], {
            "NiCl<sub>2</sub>": {"gamma_mean": 5.501, "mean_salt_activity": 27.25},
            "HCl": {"gamma_mean": 8.150, "mean_salt_activity": 59.89},
        }),
    ]
    for case_name, case_rows, expected in calibration_cases:
        predicted_rows, _, _ = compute_rows(case_rows)
        for predicted in predicted_rows:
            ref = expected.get(predicted["salt"])
            if not ref or predicted["status"] != "ok":
                continue
            calibration_rows.append({
                "case": case_name,
                "salt": predicted["salt"],
                "gamma_pred": predicted["gamma_mean"],
                "gamma_ref": ref["gamma_mean"],
                "gamma_error_pct": 100.0 * (predicted["gamma_mean"] / ref["gamma_mean"] - 1.0),
                "mean_activity_pred": predicted["mean_salt_activity"],
                "mean_activity_ref": ref["mean_salt_activity"],
                "mean_activity_error_pct": 100.0 * (predicted["mean_salt_activity"] / ref["mean_salt_activity"] - 1.0),
            })

    ion_rows = []
    for ion, molality in sorted(ion_molalities.items()):
        meta = MEISSNER_IONS.get(ion, {"label": ion, "charge": 0})
        ion_rows.append({
            "ion": meta["label"],
            "molality": molality,
            "charge": meta["charge"],
            "ionic_strength": ion_strengths.get(ion, 0.0),
        })

    return {
        "plot_type": "meissner_table",
        "water_activity": water_activity,
        "total_ionic_strength": total_i,
        "temp_c": temp_c,
        "rows": rows,
        "ion_rows": ion_rows,
        "calibration_rows": calibration_rows,
        "warning": " ".join(warnings) if warnings else None,
        "info": (
            f"Inputs are interpreted as molalities. Meissner q values are corrected to {temp_c:.0f} &deg;C. "
            "For each selected salt, pure cross-pair &Gamma;<sup>o</sup> values are calculated "
            "at the total ionic strength, then combined with the Meissner weighted "
            "log &Gamma; mixed-electrolyte equation. &gamma;<sub>&plusmn;</sub> = "
            "&Gamma;<sup>|z<sub>+</sub>z<sub>-</sub>|</sup>. Mean salt activity uses "
            "a<sub>&plusmn;</sub> = (m<sub>+</sub><sup>&nu;+</sup>m<sub>-</sub><sup>&nu;-</sup>)"
            "<sup>1/&nu;</sup>&gamma;<sub>&plusmn;</sub>."
        ),
    }


def _log_beta_from_thermo(product_id, ligand_count, temp_k):
    """Calculate Fe-Cl overall beta from formation Gibbs energies."""
    if ligand_count == 0:
        return 0.0

    gas_constant = 8.314462618
    denominator = 2.303 * gas_constant * temp_k
    g_product = _thermo_g(NBS_THERMO[product_id], temp_k)
    g_fe3 = _thermo_g(NBS_THERMO["Fe3+"], temp_k)
    g_cl = _thermo_g(NBS_THERMO["Cl-"], temp_k)
    delta_g_j = (g_product - g_fe3 - ligand_count * g_cl) * 1000.0
    return -delta_g_j / denominator


def _fe_cl_log_betas(system, temp_k):
    temp_k = int(temp_k)
    if temp_k not in system["supported_temp_k"]:
        temp_k = min(system["supported_temp_k"], key=lambda t: abs(t - temp_k))
    return [
        _log_beta_from_thermo(s["thermo_id"], s["n"], temp_k)
        for s in system["species"]
    ], temp_k


def _fe_cl_thermo_speciation(system, total_metal, temp_k):
    """Fe-Cl alpha calculation using beta values from G(T)."""
    log_betas, temp_k = _fe_cl_log_betas(system, temp_k)
    dynamic_system = {
        **system,
        "species": [
            {**s, "log_beta": log_betas[i]}
            for i, s in enumerate(system["species"])
        ],
    }
    result = _ml_log_speciation(dynamic_system, total_metal)
    result["info"] = (
        f"Fe-Cl beta values calculated at {temp_k} K from &Delta;G&deg;(T). "
        + "; ".join(
            f"log &beta;<sub>{s['n']}</sub> = {log_betas[i]:.2f}"
            for i, s in enumerate(system["species"])
            if s["n"] > 0
        )
        + "."
    )
    return result


def _pt_solubility(system, target_pt):
    """Pt(IV) chloride solubility window at the selected 25 C log K."""
    pH_lo, pH_hi = system["x_range"]
    cl_lo, cl_hi = system["y_range"]
    pH = np.linspace(pH_lo, pH_hi, 180)
    log_cl = np.linspace(cl_lo, cl_hi, 180)

    params = system["species"][0]
    log_k_25 = params["log_K_25"]
    log_k_t = log_k_25

    # log[Pt]diss = logK(T) + 6log[Cl-] - 4pH
    log_pt = log_k_t + 6.0 * log_cl[:, None] - 4.0 * pH[None, :]
    log_target = np.log10(target_pt)

    contour_y = np.linspace(cl_lo, cl_hi, 180)
    contour_x = (log_k_t + 6.0 * contour_y - log_target) / 4.0
    mask = (contour_x >= pH_lo) & (contour_x <= pH_hi)

    traces = [
        {
            "type": "heatmap",
            "x": pH.tolist(),
            "y": log_cl.tolist(),
            "z": log_pt.tolist(),
            "name": "log dissolved Pt",
        },
        {
            "type": "scatter",
            "x": contour_x[mask].tolist(),
            "y": contour_y[mask].tolist(),
            "name": f"{target_pt:.1e} M Pt contour",
        },
    ]

    warning = (
        "Simplified model: ideal activities, no sulfate competition, no activity-coefficient "
        "corrections, no mineral-specific kinetics, and an illustrative 25 &deg;C log K. "
        "Temperature dependence requires Pt Criss-Cobble thermodynamic data."
    )
    info = (
        f"Using illustrative 25 &deg;C log K = {log_k_t:.2f}. "
        "The model gives [Pt]<sub>diss</sub> &prop; [Cl<sup>-</sup>]<sup>6</sup>"
        "[H<sup>+</sup>]<sup>4</sup>."
    )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "y_label": system["y_label"],
        "warning": warning,
        "info": info,
        "plot_type": "heatmap",
        "z_label": "log dissolved Pt (M)",
        "z_range": [-12, 0],
    }


def _au_cl_oh(system, total_metal, free_cl):
    """Au(III) chloro-hydroxo, fraction vs. pH at fixed free [Cl-]."""
    pH = np.linspace(0, 14, 400)
    OH = 10.0 ** (pH - 14.0)

    species = system["species"]
    # alpha_n = K_n * (OH/Cl)^n / sum
    log_Ks = np.array([s["log_K_swap"] for s in species])
    ns = np.array([s["swap_n"] for s in species])
    Ks = 10.0 ** log_Ks

    ratio = OH / free_cl                                # (X,)
    ratio_to_n = np.power.outer(ratio, ns)              # (X, S)
    terms = ratio_to_n * Ks                             # (X, S)
    denom = terms.sum(axis=1)
    alpha = (terms.T / denom).T

    traces = []
    for i, s in enumerate(species):
        traces.append({
            "x": pH.tolist(),
            "y": alpha[:, i].tolist(),
            "name": s["name"],
        })

    # Approximation check
    approx_ok = (total_metal * 4) < (0.1 * free_cl)
    warning = None
    if not approx_ok:
        warning = (
            f"Total Au &times; 4 = {total_metal*4:.2e} M, free [Cl<sup>-</sup>] = "
            f"{free_cl:.2e} M. Excess-ligand approximation marginal."
        )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": warning,
    }


def _cu_nh3(system, total_metal):
    """
    Cu(II)-NH3 with Cu(OH)2(s) competition.

    Approach:
      - [OH-] = sqrt(Kb * [NH3])    (weak-base approximation)
      - free [Cu2+] capped by Ksp / [OH-]^2 when solid is present
      - total dissolved Cu as Cu2+ + sum_n [Cu(NH3)_n^2+]
      - if total dissolved < total_metal, solid persists; otherwise all dissolved
    """
    nh3_lo, nh3_hi = system["x_range"]
    NH3 = np.logspace(np.log10(nh3_lo), np.log10(nh3_hi), 400)

    Ksp = system["Ksp_cu_oh2"]
    Kb = system["Kb_nh3"]
    species = system["species"]
    betas = np.array([10.0 ** s["log_beta"] for s in species])
    ns = np.array([s["n"] for s in species])

    OH = np.sqrt(Kb * NH3)

    # Maximum free [Cu2+] permitted by Ksp
    cu2_max = Ksp / (OH ** 2)

    # alpha-style: relative populations among amine complexes
    # If solid is present:    [Cu2+] = cu2_max
    #   [Cu(NH3)n] = beta_n * [Cu2+] * [NH3]^n
    #   total dissolved = sum
    NH3_to_n = np.power.outer(NH3, ns)        # (X, S)
    factors = NH3_to_n * betas                # (X, S)

    # Per-mole-free-Cu factors
    total_per_free_cu = factors.sum(axis=1)   # i.e. total_dissolved / [Cu2+]

    # Solid-present case
    total_dissolved_if_solid = cu2_max * total_per_free_cu
    solid_persists = total_dissolved_if_solid < total_metal

    # When solid persists: free [Cu2+] = cu2_max; complexes follow
    # When solid dissolved: total_dissolved = total_metal; free [Cu2+] = total_metal / total_per_free_cu
    cu2_free = np.where(solid_persists, cu2_max, total_metal / total_per_free_cu)

    # Concentrations of each species
    species_conc = (factors.T * cu2_free).T   # (X, S)
    dissolved_total = species_conc.sum(axis=1)

    # Solid concentration (mol/L equivalent)
    solid_conc = np.where(solid_persists, total_metal - dissolved_total, 0.0)

    # We will plot fractions of TOTAL Cu (including any solid).
    # Add a synthetic "solid" trace.
    species_fracs = species_conc / total_metal
    solid_frac = solid_conc / total_metal

    traces = []
    # solid first so it stacks visually at low NH3
    traces.append({
        "x": NH3.tolist(),
        "y": solid_frac.tolist(),
        "name": "Cu(OH)<sub>2</sub>(s)",
    })
    for i, s in enumerate(species):
        traces.append({
            "x": NH3.tolist(),
            "y": species_fracs[:, i].tolist(),
            "name": s["name"],
        })

    # Find dissolution threshold for the annotation
    diss_idx = np.argmax(~solid_persists) if (~solid_persists).any() else None
    diss_nh3 = float(NH3[diss_idx]) if diss_idx is not None and diss_idx > 0 else None

    warning = None
    info = None
    if diss_nh3 is not None:
        info = (
            f"All Cu dissolves above [NH<sub>3</sub>] &asymp; {diss_nh3:.2f} M. "
            "Below that, Cu(OH)<sub>2</sub>(s) coexists with a small dissolved fraction."
        )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": warning,
        "info": info,
        "x_log": True,
    }


def _g_from_cp_polynomial(entry, temp_k):
    """Calculate G(T) from G298, S298, and the workbook Cp polynomial."""
    temp_ref = 298.0
    if temp_k == temp_ref:
        return entry["g298"]

    a, b, c, d = entry["cp"]
    g_ref = entry["g298"]
    s_ref = entry["s298"]

    h_integral = (
        a * (temp_k - temp_ref)
        + b * 1e-3 * (temp_k ** 2 - temp_ref ** 2) / 2.0
        + c * 1e5 * ((-1.0 / temp_k) + (1.0 / temp_ref))
        + d * 1e-6 * (temp_k ** 3 - temp_ref ** 3) / 3.0
    )
    s_integral = (
        a * np.log(temp_k / temp_ref)
        + b * 1e-3 * (temp_k - temp_ref)
        - c * 1e5 * (temp_k ** -2 - temp_ref ** -2) / 2.0
        + d * 1e-6 * (temp_k ** 2 - temp_ref ** 2) / 2.0
    )

    h_ref = g_ref + temp_ref * s_ref / 1000.0
    return h_ref + h_integral / 1000.0 - temp_k * (s_ref + s_integral) / 1000.0


def _g_from_criss_cobble_avg_cp(entry, temp_k):
    """Calculate G(T) using workbook Criss-Cobble average heat capacities."""
    temp_ref = 298.0
    if temp_k == temp_ref:
        return entry["g298"]

    avg_cp = entry["avg_cp"][int(temp_k)]
    g_ref = entry["g298"]
    s_ref = entry["s298"]
    h_ref = g_ref + temp_ref * s_ref / 1000.0
    return (
        h_ref
        + avg_cp * (temp_k - temp_ref) / 1000.0
        - temp_k * (s_ref + avg_cp * np.log(temp_k / temp_ref)) / 1000.0
    )


def _criss_cobble_entropy(entry, temp_k):
    """Estimate conventional ionic S(T) from Criss-Cobble ion-type constants."""
    temp_k = int(temp_k)
    if temp_k == 298:
        return entry["s298"]

    constants = CRISS_COBBLE[entry["ion_type"]][temp_k]
    reference = CRISS_COBBLE[entry["ion_type"]][298]
    h_reference = CRISS_COBBLE["simple_cation"][298]["h_plus_entropy"]
    h_temp = CRISS_COBBLE["simple_cation"][temp_k]["h_plus_entropy"]
    charge = entry["charge"]
    s25_cal = entry["s298"] / 4.184
    s_t_cal = (
        constants["a"]
        + constants["b"] * (s25_cal - charge * h_reference)
        - charge * h_temp
    )
    return s_t_cal * 4.184


def _g_from_criss_cobble_entropy(entry, temp_k):
    """Calculate G(T) by converting Criss-Cobble entropy to average Cp."""
    temp_ref = 298.0
    if temp_k == temp_ref:
        return entry["g298"]

    s_t = _criss_cobble_entropy(entry, temp_k)
    s_ref = entry["s298"]
    avg_cp = (s_t - s_ref) / np.log(temp_k / temp_ref)
    h_ref = entry["g298"] + temp_ref * s_ref / 1000.0
    return (
        h_ref
        + avg_cp * (temp_k - temp_ref) / 1000.0
        - temp_k * (s_ref + avg_cp * np.log(temp_k / temp_ref)) / 1000.0
    )


def _thermo_g(entry, temp_k):
    if entry["kind"] == "cp":
        return _g_from_cp_polynomial(entry, temp_k)
    if entry["kind"] == "avg_cp":
        return _g_from_criss_cobble_avg_cp(entry, temp_k)
    if entry["kind"] == "criss_cobble":
        return _g_from_criss_cobble_entropy(entry, temp_k)
    if entry["kind"] == "constant_s":
        temp_ref = 298.0
        h_ref = entry["g298"] + temp_ref * entry["s298"] / 1000.0
        return h_ref - temp_k * entry["s298"] / 1000.0
    raise ValueError(f"unknown thermo entry kind: {entry['kind']}")


def _fe_hematite_thermo_constants(temp_k):
    """Return hematite dissolution constant from G(T)."""
    temp_k = int(temp_k)
    gas_constant = 8.314462618
    denominator = 2.303 * gas_constant * temp_k

    g_fe3 = _thermo_g(NBS_THERMO["Fe3+"], temp_k)
    g_fe2o3 = _thermo_g(NBS_THERMO["Fe2O3"], temp_k)
    g_h2o = _thermo_g(NBS_THERMO["H2O"], temp_k)

    # Fe2O3(s) + 6H+ = 2Fe3+ + 3H2O(l); G(H+) = 0 by convention.
    delta_g_j = (2.0 * g_fe3 + 3.0 * g_h2o - g_fe2o3) * 1000.0
    return {
        "log_hematite_diss": -delta_g_j / denominator,
        "fe3_entropy": _criss_cobble_entropy(NBS_THERMO["Fe3+"], temp_k),
    }


def _fe_hematite_solubility(system, target_fe, temp_k):
    """Hematite-controlled Fe solubility vs pH and chloride."""
    pH_lo, pH_hi = system["x_range"]
    cl_lo, cl_hi = system["y_range"]
    pH = np.linspace(pH_lo, pH_hi, 180)
    log_cl = np.linspace(cl_lo, cl_hi, 180)
    cl = 10.0 ** log_cl

    supported_temps = system["supported_temp_k"]
    temp_k = int(temp_k)
    if temp_k not in supported_temps:
        temp_k = min(supported_temps, key=lambda t: abs(t - temp_k))

    thermo_constants = _fe_hematite_thermo_constants(temp_k)
    log_k = thermo_constants["log_hematite_diss"]

    species = system["species"]
    log_betas, temp_k = _fe_cl_log_betas(SYSTEMS["fe_cl"], temp_k)
    betas = np.array([10.0 ** log_beta for log_beta in log_betas])
    ns = np.array([s["n"] for s in species])
    distribution = np.sum(betas[None, :] * np.power.outer(cl, ns), axis=1)

    # K = [Fe3+]^2 / [H+]^6, so log[Fe3+]sat = 0.5*logK - 3*pH.
    log_fe3_sat = 0.5 * log_k - 3.0 * pH
    log_total_fe = log_fe3_sat[None, :] + np.log10(distribution)[:, None]

    log_target = np.log10(target_fe)
    contour_y = np.linspace(cl_lo, cl_hi, 180)
    contour_cl = 10.0 ** contour_y
    contour_distribution = np.sum(
        betas[None, :] * np.power.outer(contour_cl, ns),
        axis=1,
    )
    contour_x = (0.5 * log_k + np.log10(contour_distribution) - log_target) / 3.0
    mask = (contour_x >= pH_lo) & (contour_x <= pH_hi)

    traces = [
        {
            "type": "heatmap",
            "x": pH.tolist(),
            "y": log_cl.tolist(),
            "z": log_total_fe.tolist(),
            "name": "log dissolved Fe",
        },
        {
            "type": "scatter",
            "x": contour_x[mask].tolist(),
            "y": contour_y[mask].tolist(),
            "name": f"{target_fe:.1e} M Fe contour",
        },
    ]

    info = (
        f"Using hematite at {temp_k} K with log K = {log_k:.2f} for "
        "Fe<sub>2</sub>O<sub>3</sub>(s) + 6H<sup>+</sup> &hArr; 2Fe<sup>3+</sup> "
        "+ 3H<sub>2</sub>O. The free Fe<sup>3+</sup> saturation is converted to "
        "total dissolved Fe through the chloride complexation denominator. "
        + "; ".join(
            f"log &beta;<sub>{s['n']}</sub> = {log_betas[i]:.2f}"
            for i, s in enumerate(species)
            if s["n"] > 0
        )
        + "."
    )
    warning = (
        "Activities are treated as concentrations. Some higher Fe-Cl rows are calibrated "
        "provisional rows until their scanned NBS entries are manually transcribed; see the "
        "NBS Thermo Data tab."
    )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "y_label": system["y_label"],
        "warning": warning,
        "info": info,
        "plot_type": "heatmap",
        "z_label": "log dissolved Fe (M)",
        "z_range": [-12, 0],
    }


def _ni_thermo_constants(temp_k):
    """Return beta and acid/solid constants calculated from G(T)."""
    temp_k = int(temp_k)
    gas_constant = 8.314462618
    denominator = 2.303 * gas_constant * temp_k

    g_ni = _thermo_g(NI_THERMO["Ni2+"], temp_k)
    g_nh3 = _thermo_g(NI_THERMO["NH3"], temp_k)
    g_nh4 = _thermo_g(NI_THERMO["NH4+"], temp_k)
    g_h2o = _thermo_g(NI_THERMO["H2O"], temp_k)
    g_ni_oh2 = _thermo_g(NI_THERMO["Ni(OH)2"], temp_k)

    log_betas = [0.0]
    for n in range(1, 7):
        g_complex = _thermo_g(NI_THERMO[f"Ni(NH3){n}"], temp_k)
        delta_g_j = (g_complex - g_ni - n * g_nh3) * 1000.0
        log_betas.append(-delta_g_j / denominator)

    # NH3 + H+ = NH4+
    log_nh3_h_assoc = -((g_nh4 - g_nh3) * 1000.0) / denominator

    # Ni(OH)2(s) + 2H+ = Ni2+ + 2H2O
    log_ni_oh2_diss = -((g_ni + 2.0 * g_h2o - g_ni_oh2) * 1000.0) / denominator

    return {
        "log_betas": log_betas,
        "log_nh3_h_assoc": log_nh3_h_assoc,
        "log_ni_oh2_diss": log_ni_oh2_diss,
    }


def _ni_nh3_h2o(system, total_metal, total_nh3, temp_k):
    """Ni(II)-NH3-H2O speciation vs pH, including Ni(OH)2(s)."""
    pH_lo, pH_hi = system["x_range"]
    pH = np.linspace(pH_lo, pH_hi, 400)
    H = 10.0 ** (-pH)

    supported_temps = system["supported_temp_k"]
    temp_k = int(temp_k)
    if temp_k not in supported_temps:
        temp_k = min(supported_temps, key=lambda t: abs(t - temp_k))

    species = system["species"]
    thermo_constants = _ni_thermo_constants(temp_k)
    betas = np.array([10.0 ** log_beta for log_beta in thermo_constants["log_betas"]])
    ns = np.array([s["n"] for s in species])

    nh3_h_assoc = 10.0 ** thermo_constants["log_nh3_h_assoc"]
    ni_oh2_diss = 10.0 ** thermo_constants["log_ni_oh2_diss"]

    free_nh3 = np.zeros_like(pH)
    species_conc = np.zeros((len(pH), len(species)))
    solid_conc = np.zeros_like(pH)
    solid_persists = np.zeros_like(pH, dtype=bool)

    def concentrations_at(ph_index, nh3_free):
        factors = betas * (nh3_free ** ns)
        total_per_free_ni = factors.sum()
        ni2_if_all_dissolved = total_metal / total_per_free_ni
        ni2_saturation = ni_oh2_diss * (H[ph_index] ** 2)
        solid_here = ni2_if_all_dissolved > ni2_saturation
        ni2_free = ni2_saturation if solid_here else ni2_if_all_dissolved
        aqueous = factors * ni2_free
        solid = max(total_metal - aqueous.sum(), 0.0)
        return aqueous, solid, solid_here

    for j in range(len(pH)):
        # Solve NH3 mass balance:
        # total NH3 = free NH3 + NH4+ + sum(n * Ni(NH3)n).
        lo = 0.0
        hi = max(total_nh3, 1e-30)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            aqueous_mid, _, _ = concentrations_at(j, mid)
            nh4_mid = nh3_h_assoc * H[j] * mid
            bound_mid = float(np.dot(ns, aqueous_mid))
            balance_mid = mid + nh4_mid + bound_mid - total_nh3
            if balance_mid > 0:
                hi = mid
            else:
                lo = mid

        nh3_free = 0.5 * (lo + hi)
        aqueous, solid, solid_here = concentrations_at(j, nh3_free)
        free_nh3[j] = nh3_free
        species_conc[j, :] = aqueous
        solid_conc[j] = solid
        solid_persists[j] = solid_here

    traces = [
        {
            "x": pH.tolist(),
            "y": (solid_conc / total_metal).tolist(),
            "name": "Ni(OH)<sub>2</sub>(s)",
        }
    ]
    for i, s in enumerate(species):
        traces.append({
            "x": pH.tolist(),
            "y": (species_conc[:, i] / total_metal).tolist(),
            "name": s["name"],
        })

    solid_indices = np.where(solid_persists)[0]
    if solid_indices.size:
        pH_first = float(pH[solid_indices[0]])
        pH_last = float(pH[solid_indices[-1]])
        solid_note = (
            f"Ni(OH)<sub>2</sub>(s) is stable from about pH {pH_first:.1f} "
            f"to {pH_last:.1f} at these settings."
        )
    else:
        solid_note = "All Ni remains dissolved across the plotted pH range at these settings."

    info = (
        f"Using workbook thermodynamic data at {temp_k} K and total NH<sub>3</sub> = "
        f"{total_nh3:.2e} M. Free NH<sub>3</sub> is solved from the full ammonia "
        f"mass balance, including NH<sub>4</sub><sup>+</sup> and Ni-bound ammonia. "
        "Beta values are calculated from &Delta;G&deg;(T), using Criss-Cobble average "
        "heat capacities for aqueous ions and complexes. "
        f"{solid_note}"
    )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": None,
        "info": info,
    }


def _nbs_thermo_table():
    rows = []
    for species_id, entry in NBS_THERMO.items():
        cp = entry.get("cp")
        rows.append({
            "id": species_id,
            "species": entry["display"],
            "phase": entry["phase"],
            "model": entry["kind"],
            "g298": entry["g298"],
            "s298": entry["s298"],
            "charge": entry.get("charge", ""),
            "ion_type": entry.get("ion_type", ""),
            "cp": "" if cp is None else ", ".join(f"{v:g}" for v in cp),
            "source": entry["source"],
            "note": entry["note"],
        })

    beta_rows = []
    fe_system = SYSTEMS["fe_cl"]
    for temp_k in fe_system["supported_temp_k"]:
        log_betas, _ = _fe_cl_log_betas(fe_system, temp_k)
        beta_rows.append({
            "temp_k": temp_k,
            **{
                f"log_beta_{s['n']}": log_betas[i]
                for i, s in enumerate(fe_system["species"])
                if s["n"] > 0
            },
        })

    return {
        "plot_type": "thermo_table",
        "rows": rows,
        "beta_rows": beta_rows,
        "warning": (
            "The Wagman NBS PDF in Example speciation is scanned, so the app uses a curated "
            "thermo table rather than automatic PDF extraction. Rows labelled calibrated "
            "provisional should be replaced when those NBS entries are manually transcribed."
        ),
        "info": (
            "Fe-Cl beta values are calculated from these rows using "
            "log &beta;<sub>n</sub>(T) = -&Delta;G&deg;<sub>formation</sub>(T)/(2.303RT)."
        ),
        "x_label": "",
    }


# -----------------------------------------------------------------------------
# Routes
# -----------------------------------------------------------------------------
@app.route("/")
def index():
    systems_meta = {
        k: {
            "title": v["title"],
            "kind": v["kind"],
            "notes": v["notes"],
            "default_total_metal_log": v["default_total_metal_log"],
            "default_cl": v.get("default_cl"),
            "default_temp_k": v.get("default_temp_k"),
            "supported_temp_k": v.get("supported_temp_k"),
            "default_total_nh3": v.get("default_total_nh3"),
            "default_temp_c": v.get("default_temp_c"),
            "supports_total_ligand_axis": v.get("supports_total_ligand_axis", False),
            "hide_total_metal_control": v.get("hide_total_metal_control", False),
            "total_metal_log_max": v.get("total_metal_log_max", 0),
            "meissner_electrolytes": [
                {"id": key, "label": value["label"], "q25": value["q25"]}
                for key, value in MEISSNER_ELECTROLYTES.items()
            ] if v.get("kind") == "meissner" else [],
            "metal": v["metal"],
            "constants": [
                {"label": s["name"], **{kk: vv for kk, vv in s.items() if kk != "name"}}
                for s in v["species"]
            ],
        }
        for k, v in SYSTEMS.items()
    }
    return render_template("index.html", systems=systems_meta)


@app.route("/api/speciation/<system_id>")
def speciation(system_id):
    if system_id not in SYSTEMS:
        return jsonify({"error": "unknown system"}), 404

    system = SYSTEMS[system_id]
    total_metal = float(request.args.get(
        "total_metal", 10.0 ** system["default_total_metal_log"]
    ))

    kind = system["kind"]
    if kind == "metal_hydrolysis":
        result = _metal_hydrolysis_speciation(system, total_metal)
    elif kind == "acid_base":
        result = _acid_base_speciation(system)
    elif kind == "sulfuric_acid":
        balance_view = request.args.get("balance", "hydrogen")
        result = _sulfuric_acid_speciation(system, balance_view)
    elif kind == "ml_log":
        ligand_axis = request.args.get("ligand_axis", "free")
        if ligand_axis == "total" and system.get("supports_total_ligand_axis"):
            result = _ml_total_ligand_speciation(system, total_metal)
        else:
            result = _ml_log_speciation(system, total_metal)
    elif kind == "pb_cl_solubility":
        result = _pb_cl_solubility(system, total_metal)
    elif kind == "meissner":
        selected = []
        for idx in range(1, 4):
            salt = request.args.get(f"salt{idx}", "")
            molality = float(request.args.get(f"molality{idx}", "0") or 0)
            if salt and molality > 0:
                selected.append({"salt": salt, "molality": molality})
        temp_c = float(request.args.get("temp_c", system.get("default_temp_c", 25)))
        result = _meissner_table(selected, temp_c)
    elif kind == "fe_cl_thermo":
        temp_k = int(float(request.args.get("temp_k", system.get("default_temp_k", 298))))
        result = _fe_cl_thermo_speciation(system, total_metal, temp_k)
    elif kind == "pt_solubility":
        result = _pt_solubility(system, total_metal)
    elif kind == "fe_hematite_solubility":
        temp_k = int(float(request.args.get("temp_k", system.get("default_temp_k", 298))))
        result = _fe_hematite_solubility(system, total_metal, temp_k)
    elif kind == "au_cl_oh":
        free_cl = float(request.args.get("free_cl", system.get("default_cl", 1.0)))
        result = _au_cl_oh(system, total_metal, free_cl)
    elif kind == "cu_nh3":
        result = _cu_nh3(system, total_metal)
    elif kind == "ni_nh3_h2o":
        total_nh3 = float(request.args.get("total_nh3", system.get("default_total_nh3", 6.0)))
        temp_k = int(float(request.args.get("temp_k", system.get("default_temp_k", 298))))
        result = _ni_nh3_h2o(system, total_metal, total_nh3, temp_k)
    elif kind == "thermo_table":
        result = _nbs_thermo_table()
    elif kind == "hydrolysis_summary_table":
        result = _first_hydrolysis_table(system)
    else:
        return jsonify({"error": "unknown kind"}), 500

    result["title"] = system["title"]
    return jsonify(result)


if __name__ == "__main__":
    import os
    port = int(os.environ.get("PORT", 5000))
    host = os.environ.get("HOST", "0.0.0.0")
    app.run(host=host, port=port, debug=False)
