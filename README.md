# Speciation Diagram App

Interactive speciation-diagram tool for complexation chemistry and chloride
hydrometallurgy.

## Systems

- **Ca(II) hydrolysis** — weak Ca²⁺ hydrolysis with Ca(OH)₂(aq), Ca(OH)₂(s), and calculated unadjusted solution pH
- **Ni(II) hydrolysis** — dilute Ni²⁺ / NiOH⁺ / Ni(OH)₂ speciation vs. pH with Ni(OH)₂(s) saturation
- **Fe(III) hydrolysis** — strong Fe³⁺ hydrolysis with Fe(OH)₃(s) saturation and calculated solution pH
- **First hydrolysis pH comparison** — Martell-Smith first-hydrolysis pH table and √(CK₁) estimate at C = 10⁻⁶ and 10⁻³ M
- **Cyanide acid-base speciation** — HCN/CN⁻ fraction vs. pH with pKₐ = 9.2
- **Sulfuric acid speciation** — original acid-proton distribution vs. total analytical acid concentration
- **Cd(II)–Cl** — fraction vs. log[Cl⁻]
- **Pb(II)–Cl** — fraction vs. free or total log[Cl⁻] using the example-slide beta values
- **Pb(II)–Cl solubility** — Pb-Cl species and PbCl₂(s) inventory vs. free chloride at fixed total Pb
- **Meissner mixed-electrolyte activities** — water activity, mean activity coefficients, and salt activities for up to three strong electrolytes
- **Cu(II)–NH₃ / Cu(OH)₂(s)** — fraction vs. [NH₃] with solid competition
- **Ni(II)–NH₃–H₂O / Ni(OH)₂(s)** — fraction vs. pH using Ni workbook beta values
- **Au(III)–Cl–OH** — fraction vs. pH at fixed free [Cl⁻]
- **Fe(III)–Cl** — fraction vs. log[Cl⁻] with beta values calculated from ΔG°(T)
- **Fe(III)–Cl–H₂O / hematite** — log dissolved Fe vs. pH and log[Cl⁻]
- **Pt(IV) chloride solubility window** — log dissolved Pt vs. pH and log[Cl⁻]
- **NBS Thermo Data** — source thermodynamic rows and calculated Fe-Cl beta table

Total metal concentration is adjustable for speciation systems; for the Pt
solubility windows the same control sets a target dissolved-metal contour. Free
[Cl⁻] is adjustable for the Au system. Total ammonia and temperature are
adjustable for the Ni system; temperature is also adjustable for the Fe-Cl and
hematite Fe solubility windows. A warning banner appears when model assumptions
are especially important.

## Run locally

```bash
pip install -r requirements.txt
python app.py
# open http://localhost:5000
```

## Deploy on Render

1. Push this directory to a GitHub repository.
2. On Render, **New → Web Service**, connect the repo.
3. Render auto-detects `render.yaml` and configures the build.
   - Build: `pip install -r requirements.txt`
   - Start: `gunicorn app:app`
4. First deploy on the free tier takes 2–5 minutes. The free tier spins
   down after 15 minutes of inactivity and takes ~30 seconds to wake up
   on the next request.

## File layout

```
.
├── app.py              # Flask app + speciation maths
├── templates/
│   └── index.html      # UI (Plotly + vanilla JS)
├── requirements.txt
├── render.yaml         # Render service config
└── README.md
```

## Caveats

- All calculations use the **excess-ligand approximation** (free ≈ total).
  When the assumption is dubious, a warning is shown.
- Temperature-dependent Ni and Fe calculations are documented in
  `THERMO_EQUATIONS.md`.
- Stability constants are simplified values at 25 °C unless a
  temperature-dependent model is specified.
- The Au(III) chloro-hydroxo model uses literature-style effective swap
  constants; mixed-species data in the literature varies significantly.
- The Pt(IV) solubility-window model assumes oxidized Pt and uses
  Pt(OH)₄(s) + 6Cl⁻ + 4H⁺ ⇌ [PtCl₆]²⁻ + 4H₂O with an illustrative 25 °C
  log K. Temperature dependence requires Pt Criss-Cobble thermodynamic data.
- The Cu–NH₃ model includes Cu(OH)₂(s) competition and computes pH
  self-consistently from NH₃ hydrolysis (weak-base approximation:
  [OH⁻] = √(K_b·[NH₃])).
- The Pb-Cl model uses log β values from the Pb-Cl speciation slides.
  It can plot against free chloride directly or solve the chloride mass balance
  to plot against total chloride.
- The Meissner tab uses the 25 °C q constants embedded from Meissner's paper
  and examples. Inputs are treated as molalities; molarity-to-molality
  conversion would require solution density. NiCl₂ is fitted to the supplied
  1.5 molal calibration point, and the tab includes a NiCl₂/HCl calibration
  check table. The temperature slider applies Meissner's empirical q correction
  over 25–120 °C.
- The Ni-NH₃-H₂O model calculates elevated-temperature beta values from the
  Ni workbook's ΔG° and Criss-Cobble average heat-capacity data, with
  NH₄⁺/NH₃ buffering, ammonia mass balance, and Ni(OH)₂(s) competition.
- The Ni hydrolysis model uses the two dilute mononuclear dissociation steps
  for Ni²⁺ + H₂O ⇌ NiOH⁺ + H⁺ and
  NiOH⁺ + H₂O ⇌ Ni(OH)₂ + H⁺. It assumes total Ni below 10⁻³ M, omits
  polynuclear nickel species, and adds Ni(OH)₂(s) when the Ksp cap is reached.
- The Ca, Ni, and Fe hydrolysis tabs include a dashed marker for the calculated
  unadjusted salt-solution pH from charge balance at the selected metal
  concentration. The conditional speciation curves answer what happens if pH is
  imposed; the marker answers where an unadjusted chloride/nitrate salt solution
  lands.
- The Fe hematite solubility model calculates a temperature-dependent free
  Fe³⁺ cap from Fe₂O₃(s) + 6H⁺ ⇌ 2Fe³⁺ + 3H₂O, then converts that to total
  dissolved Fe using the chloride complexation denominator. Fe-Cl beta values
  are calculated from ΔG°(T); rows still marked as calibrated provisional rows in
  the NBS Thermo Data tab should be replaced when the scanned NBS entries are
  manually transcribed.
- For plant-design–grade speciation, use a code with activity-coefficient
  corrections (OLI, HSC, PHREEQC).

## Notes for extending

- Add a new system by appending to the `SYSTEMS` dict in `app.py` and,
  if it needs a new calculation kind, adding a `_kind(...)` function and
  branching in the `/api/speciation/<system_id>` route.
- For a richer model (activity coefficients, temperature dependence,
  mixed-metal systems), the natural next step is to swap the closed-form
  α calculation for a numerical mass-balance solver (e.g. `scipy.optimize`).
