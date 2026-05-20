"""
Speciation Diagram App
======================
Interactive web app for plotting speciation diagrams for the systems in
Day 1 of the Complexation Chemistry & Chloride Hydrometallurgy short course.

Systems implemented:
  - Cd(II)-Cl       : fraction vs. log[Cl-]
  - Cu(II)-NH3/OH   : fraction vs. [NH3], with Cu(OH)2(s) competition
  - Au(III)-Cl-OH   : fraction vs. pH
  - Fe(III)-Cl      : fraction vs. log[Cl-]
  - Pt(IV)-Cl       : fraction aquated vs. log[Cl-]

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
# All values are simplified, teaching-grade constants at 25 C, low ionic
# strength, idealised activity behaviour. They match the problem set packet.

SYSTEMS = {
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
    "fe_cl": {
        "title": "Fe(III)-Cl",
        "x_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [-2, 1],
        "metal": "Fe",
        "species": [
            {"name": "Fe<sup>3+</sup>",            "n": 0, "log_beta": 0.0},
            {"name": "FeCl<sup>2+</sup>",          "n": 1, "log_beta": 1.5},
            {"name": "FeCl<sub>2</sub><sup>+</sup>", "n": 2, "log_beta": 2.1},
            {"name": "FeCl<sub>3</sub>",           "n": 3, "log_beta": 1.1},
            {"name": "FeCl<sub>4</sub><sup>-</sup>", "n": 4, "log_beta": -0.8},
        ],
        "default_total_metal_log": -2,
        "kind": "ml_log",
        "max_cn": 4,
        "notes": (
            "Fe(III) speciation vs. free [Cl<sup>-</sup>]. The anionic "
            "[FeCl<sub>4</sub>]<sup>-</sup> is always a minority species "
            "under these constants, but its concentration rises sharply "
            "with [Cl<sup>-</sup>] - the basis for anion-exchange Fe capture."
        ),
    },
    "pt_aq": {
        "title": "Pt(IV)-Cl aquation",
        "x_label": "log [Cl<sup>-</sup>] (M)",
        "x_range": [-3, 1],
        "metal": "Pt",
        # Simple two-species model: [PtCl6]2- and [PtCl5(H2O)]-
        # K1 = [PtCl5(H2O)-][Cl-]/[PtCl6 2-] = 1e-2
        # So ratio [aquated]/[hexa] = K1/[Cl-]
        "species": [
            {"name": "[PtCl<sub>6</sub>]<sup>2-</sup>",         "n": 0, "log_beta": 0.0},
            {"name": "[PtCl<sub>5</sub>(H<sub>2</sub>O)]<sup>-</sup>", "n": -1, "log_beta": -2.0},  # K1 = 1e-2; n=-1 means Cl- is released
        ],
        "default_total_metal_log": -1.3,  # 0.05 M
        "kind": "pt_aquation",
        "max_cn": 6,
        "notes": (
            "Pt(IV) aquation: [PtCl<sub>6</sub>]<sup>2-</sup> + H<sub>2</sub>O "
            "&hArr; [PtCl<sub>5</sub>(H<sub>2</sub>O)]<sup>-</sup> + Cl<sup>-</sup>, "
            "K<sub>1</sub> &asymp; 10<sup>-2</sup>. Only the first aquation step is shown. "
            "At very low [Cl<sup>-</sup>] the excess-ligand approximation fails - watch the warning banner."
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
            "all Cu dissolves. Matches Problem Set 1 Q3."
        ),
    },
}


# -----------------------------------------------------------------------------
# Speciation calculators
# -----------------------------------------------------------------------------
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


def _pt_aquation(system, total_metal):
    """Pt(IV)-Cl aquation, only first step."""
    x_lo, x_hi = system["x_range"]
    log_L = np.linspace(x_lo, x_hi, 400)
    L = 10.0 ** log_L

    K1 = 1e-2  # K1 = [aquated][Cl]/[hexa]
    # ratio [aquated]/[hexa] = K1/[Cl]
    ratio = K1 / L
    frac_aq = ratio / (1 + ratio)
    frac_hexa = 1 / (1 + ratio)

    traces = [
        {"x": log_L.tolist(), "y": frac_hexa.tolist(), "name": "[PtCl<sub>6</sub>]<sup>2-</sup>"},
        {"x": log_L.tolist(), "y": frac_aq.tolist(),   "name": "[PtCl<sub>5</sub>(H<sub>2</sub>O)]<sup>-</sup>"},
    ]

    # Mass-balance check: 6 * [Pt total] vs [Cl] free
    max_cn = system["max_cn"]
    min_L = L.min()
    approx_ok = (total_metal * max_cn) < (0.1 * min_L)
    warning = None
    if not approx_ok:
        warning = (
            f"Chloride mass-balance check: total Pt &times; 6 = {total_metal*6:.2e} M of "
            f"Cl<sup>-</sup> is bound in [PtCl<sub>6</sub>]<sup>2-</sup> alone. "
            f"Where this exceeds ~10% of free [Cl<sup>-</sup>] on the plot, the excess-ligand "
            "approximation fails and the calculation is mass-balance inconsistent. "
            "This is the deliberate teaching point of Problem Set 3 Q2(b)."
        )

    return {
        "traces": traces,
        "x_label": system["x_label"],
        "warning": warning,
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
    if kind == "ml_log":
        result = _ml_log_speciation(system, total_metal)
    elif kind == "pt_aquation":
        result = _pt_aquation(system, total_metal)
    elif kind == "au_cl_oh":
        free_cl = float(request.args.get("free_cl", system.get("default_cl", 1.0)))
        result = _au_cl_oh(system, total_metal, free_cl)
    elif kind == "cu_nh3":
        result = _cu_nh3(system, total_metal)
    else:
        return jsonify({"error": "unknown kind"}), 500

    result["title"] = system["title"]
    return jsonify(result)


if __name__ == "__main__":
    import os
    port = int(os.environ.get("PORT", 5000))
    app.run(host="0.0.0.0", port=port, debug=False)
