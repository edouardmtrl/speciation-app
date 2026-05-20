# Speciation Diagram App

Interactive speciation-diagram tool for the Day 1 short course
(Complexation Chemistry & Chloride Hydrometallurgy).

## Systems

- **Cd(II)–Cl** — fraction vs. log[Cl⁻] (Problem Set 1 Q2)
- **Cu(II)–NH₃ / Cu(OH)₂(s)** — fraction vs. [NH₃] with solid competition (Problem Set 1 Q3)
- **Au(III)–Cl–OH** — fraction vs. pH at fixed free [Cl⁻] (Problem Set 2 Q1)
- **Fe(III)–Cl** — fraction vs. log[Cl⁻] (Problem Set 3 Q1)
- **Pt(IV)–Cl aquation** — fraction vs. log[Cl⁻] (Problem Set 3 Q2)

Total metal concentration is adjustable for all systems; free [Cl⁻] is
adjustable for the Au system. A warning banner appears when the
excess-ligand approximation is dubious.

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
   on the next request — fine for a classroom tool.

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
- Stability constants are simplified, teaching-grade values at 25 °C.
- The Au(III) chloro-hydroxo model uses literature-style effective swap
  constants; mixed-species data in the literature varies significantly.
- The Cu–NH₃ model includes Cu(OH)₂(s) competition and computes pH
  self-consistently from NH₃ hydrolysis (weak-base approximation:
  [OH⁻] = √(K_b·[NH₃])).
- For plant-design–grade speciation, use a code with activity-coefficient
  corrections (OLI, HSC, PHREEQC).

## Notes for extending

- Add a new system by appending to the `SYSTEMS` dict in `app.py` and,
  if it needs a new calculation kind, adding a `_kind(...)` function and
  branching in the `/api/speciation/<system_id>` route.
- For a richer model (activity coefficients, temperature dependence,
  mixed-metal systems), the natural next step is to swap the closed-form
  α calculation for a numerical mass-balance solver (e.g. `scipy.optimize`).
