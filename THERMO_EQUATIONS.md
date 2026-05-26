# Thermodynamic Equations Used

This file documents the temperature-dependent calculations used by the app.

## Metal Hydrolysis Diagrams

The Ca, Ni, and Fe hydrolysis diagrams use dilute mononuclear hydrolysis
steps of the form:

```text
M^z+ + nH2O = M(OH)n^(z-n)+ + nH+
```

The app stores stepwise `pK` values and converts them to overall constants:

```text
beta_n = K1*K2*...*Kn
```

For each imposed pH, the relative terms are:

```text
M^z+             : 1
M(OH)^(z-1)+     : beta_1 / [H+]
M(OH)2^(z-2)+    : beta_2 / [H+]^2
...
```

When no hydroxide solid is present:

```text
[M^z+]free = [M]total / sum(relative terms)
```

The plotted aqueous fractions are each species concentration divided by total
metal. These diagrams omit polynuclear hydrolysis species.

### Hydroxide Solid Cap

For Ni and Fe, the app also applies a hydroxide solubility cap:

```text
M(OH)z(s) = M^z+ + zOH-
Ksp = [M^z+]free [OH-]^z
```

so:

```text
[OH-] = 10^(pH - 14)
[M^z+]sat = Ksp / [OH-]^z
```

If the all-dissolved hydrolysis mass balance would require free metal above
`[M^z+]sat`, free metal is capped at `[M^z+]sat`, aqueous hydrolysis
concentrations are recalculated from that capped value, and the remaining
metal is plotted as the hydroxide solid.

### Unadjusted Salt-Solution pH Marker

The dashed vertical marker solves the pH of an unadjusted chloride or nitrate
salt solution at the selected total metal concentration. For a salt `MClz` or
`M(NO3)z`, the spectator anion concentration is `z*[M]total`, and charge
balance is:

```text
sum(charge_i * [hydrolysis species_i]) + [H+]
  = z*[M]total + [OH-]
```

with:

```text
[OH-] = Kw/[H+]
```

The app solves this one-dimensional charge-balance equation numerically. The
conditional curves answer "what if the pH is imposed?", while the dashed marker
answers "what pH does this salt solution naturally make?"

## Ni-NH3-H2O System

The Ni tab uses thermodynamic data extracted from:

`Example speciation/Ni Calc Sheet Assignment 2 - 2021.xls`

The app does not use van't Hoff scaling for Ni beta values. It calculates
standard Gibbs energies at each supported temperature, then calculates beta
values from reaction Gibbs energies.

Supported temperatures are:

```text
298 K, 333 K, 373 K, 423 K, 473 K, 573 K, 653 K
```

### Neutral/Solid Species With Cp Polynomials

For species with heat-capacity coefficients, the workbook equation is:

```text
Cp(T) = A + B*10^-3*T + C*10^5*T^-2 + D*10^-6*T^2
```

with `Cp` in J mol^-1 K^-1 and `T` in K.

The app computes:

```text
H(T) = H(298) + integral_298^T Cp(T) dT
S(T) = S(298) + integral_298^T Cp(T)/T dT
G(T) = H(T) - T*S(T)
```

where:

```text
H(298) = G(298) + 298*S(298)
```

The integrated terms are:

```text
integral Cp dT =
  A(T - T0)
  + B*10^-3*(T^2 - T0^2)/2
  + C*10^5*(-1/T + 1/T0)
  + D*10^-6*(T^3 - T0^3)/3
```

```text
integral Cp/T dT =
  A*ln(T/T0)
  + B*10^-3*(T - T0)
  - C*10^5*(T^-2 - T0^-2)/2
  + D*10^-6*(T^2 - T0^2)/2
```

with `T0 = 298 K`.

### Aqueous Ions And Complexes

For aqueous ions and complexes, the workbook provides Criss-Cobble average
heat capacities, `AvCp(298 -> T)`, at the supported temperatures.

The app uses the workbook form:

```text
H(T) = H(298) + AvCp*(T - 298)
S(T) = S(298) + AvCp*ln(T/298)
G(T) = H(T) - T*S(T)
```

This reproduces the workbook elevated-temperature `G°` columns.

### Beta Values

For nickel ammine complex formation:

```text
Ni2+ + n NH3 = Ni(NH3)n2+
```

the app calculates:

```text
Delta G°n(T) = G°[Ni(NH3)n2+, T] - G°[Ni2+, T] - n*G°[NH3(aq), T]
```

```text
log beta_n(T) = -Delta G°n(T) / (2.303*R*T)
```

### Ammonia Protonation

For:

```text
NH3 + H+ = NH4+
```

the app calculates:

```text
log K_NH4(T) = -(G°[NH4+, T] - G°[NH3(aq), T]) / (2.303*R*T)
```

At each pH:

```text
[NH4+] = K_NH4(T) * [H+] * [NH3]free
```

### Ni(OH)2(s) Competition

For:

```text
Ni(OH)2(s) + 2H+ = Ni2+ + 2H2O
```

the app calculates:

```text
log K_diss(T) =
  -(G°[Ni2+, T] + 2G°[H2O, T] - G°[Ni(OH)2(s), T]) / (2.303*R*T)
```

Then:

```text
[Ni2+]sat = K_diss(T) * [H+]^2
```

If the all-dissolved nickel mass balance would require `[Ni2+]` above this
saturation value, Ni(OH)2(s) is present and `[Ni2+]` is capped at
`[Ni2+]sat`.

### Ammonia Mass Balance

At each pH, free ammonia is solved from:

```text
[NH3]total = [NH3]free + [NH4+] + sum(n * [Ni(NH3)n2+])
```

using bisection over `[NH3]free`.

The nickel species are then:

```text
[Ni(NH3)n2+] = beta_n(T) * [Ni2+] * [NH3]free^n
```

Fractions are plotted against total nickel, including any Ni(OH)2(s).

## Fe(III)-Cl Thermodynamic Beta Values

The Fe-Cl tab and hematite solubility tab use the curated thermodynamic rows
shown in the app's NBS Thermo Data tab. The scanned Wagman NBS PDF is included
in `Example speciation/`, but it is not machine-readable in this environment,
so rows that are not yet manually transcribed are marked as calibrated
provisional rows in the app.

The calculation does not use van't Hoff scaling. For each species, the app first
computes `G°(T)`, then computes the reaction Gibbs energy for complex formation.

Supported temperatures are:

```text
298 K, 333 K, 373 K, 423 K, 473 K
```

### Criss-Cobble Entropy For Aqueous Ions

Criss-Cobble Table III gives ion-type constants `a(T)` and `b(T)`, plus the
standard entropy of H+ on the same temperature scale. For a cation with charge
`z`, the app converts the conventional 298 K ionic entropy to conventional
entropy at `T` using:

```text
S_T = a_T + b_T*(S_298 - z*S_H+,298) - z*S_H+,T
```

The Table III constants are in cal mol^-1 K^-1; the app converts to/from J
mol^-1 K^-1 around this calculation.

The resulting entropy is converted to an average heat capacity:

```text
AvCp(298 -> T) = (S_T - S_298) / ln(T/298)
```

and then to Gibbs energy using:

```text
H(T) = H(298) + AvCp*(T - 298)
S(T) = S(298) + AvCp*ln(T/298)
G(T) = H(T) - T*S(T)
```

The same conventional-entropy correction is applied to anions using the
Criss-Cobble simple-anion `a(T)` and `b(T)` constants.

### Fe-Cl Formation Constants

For each Fe-Cl complex:

```text
Fe3+ + nCl- = FeCln^(3-n)
```

the app calculates:

```text
Delta G°n(T) = G°[FeCln^(3-n), T] - G°[Fe3+, T] - n*G°[Cl-, T]
```

```text
log beta_n(T) = -Delta G°n(T) / (2.303*R*T)
```

The chloride complexation denominator is then:

```text
D = 1 + beta1(T)[Cl-] + beta2(T)[Cl-]^2 + beta3(T)[Cl-]^3 + beta4(T)[Cl-]^4
```

## Fe(III)-Cl-H2O Hematite Solubility

The Fe hematite tab uses the same Fe-Cl beta calculation above, plus
temperature-dependent hematite dissolution. Hematite and water use Cp
polynomial rows, and Fe3+ uses the Criss-Cobble simple-cation treatment.

### Hematite Dissolution Constant

For:

```text
Fe2O3(s) + 6H+ = 2Fe3+ + 3H2O
```

the app calculates:

```text
Delta G°(T) = 2G°[Fe3+, T] + 3G°[H2O, T] - G°[Fe2O3(s), T]
```

```text
log K_hem(T) = -Delta G°(T) / (2.303*R*T)
```

with `G°[H+] = 0` by convention.

The free ferric saturation limit is:

```text
K_hem = [Fe3+]^2 / [H+]^6
```

```text
log[Fe3+]sat = 0.5*log K_hem - 3*pH
```

```text
[Fe]diss,total = [Fe3+]sat * D
```

This means hematite controls free Fe3+, while chloride complexation raises the
total dissolved Fe that can coexist with hematite.

## Pt(IV) Solubility Window

The Pt tab currently uses only an illustrative 25 °C log K for:

```text
Pt(OH)4(s) + 6Cl- + 4H+ = [PtCl6]2- + 4H2O
```

The temperature slider has been removed because no Pt Criss-Cobble
thermodynamic data are currently embedded. To add temperature dependence
without van't Hoff scaling, the app needs compatible `G°298`, `S°298`, and
Criss-Cobble average heat-capacity data, or equivalent elevated-temperature
`G°(T)` values, for:

```text
Pt(OH)4(s), Cl-, [PtCl6]2-, H2O
```

with the same standard-state convention as the rest of the model.

## Pb(II)-Cl PbCl2(s) Solubility

The Pb(II)-Cl solubility tab calculates the Pb-Cl inventory as a function of
imposed free chloride at a selected total analytical Pb concentration. The solid
equilibrium is:

```text
PbCl2(s) = Pb2+ + 2Cl-
Ksp = [Pb2+][Cl-]^2
```

using:

```text
Ksp = 1.5e-5
[Pb2+]sat = Ksp/[Cl-]^2
```

For the aqueous chloride complexes:

```text
Pb2+ + nCl- = PbCln^(2-n)
```

the app uses the stored overall beta values:

```text
[PbCln^(2-n)] = beta_n [Pb2+][Cl-]^n
```

At each free chloride value, the all-dissolved lead distribution is first
calculated from:

```text
D = sum(beta_n[Cl-]^n)
[Pb2+]all-dissolved = [Pb]total/D
```

If this all-dissolved value is below the saturation cap, no solid is present.
If it exceeds the saturation cap, free Pb2+ is set to `[Pb2+]sat` and the
dissolved complex concentrations are recalculated:

```text
[PbCln^(2-n)]sat = beta_n [Pb2+]sat [Cl-]^n
```

The remaining lead is assigned to the solid line:

```text
[PbCl2(s)] as Pb = [Pb]total - sum([PbCln^(2-n)]sat)
```

The y-axis reports each species as a fraction of total analytical Pb. Hover
values report the underlying molar concentrations.

## Meissner Mixed-Electrolyte Activities

The Meissner tab follows the notation of Meissner's mixed-electrolyte paper.
Inputs are interpreted as molalities, because the method is written on the
molal scale.

For each ion:

```text
I_i = 0.5 m_i z_i^2
I_T = sum(I_i)
```

The tab applies Meissner's empirical temperature correction over 25-120 °C:

```text
q_t = q_25[1 - 0.0027(t - 25) / |z_i z_j|]
```

For a pure cation-anion pair, the tab uses Meissner's reduced activity
coefficient:

```text
Gamma = gamma_mean^(1 / |z+ z-|)
```

with equation 4:

```text
Gamma = [1 + B(1 + 0.1I)^q - B] Gamma*
B = 0.75 - 0.065q
log10(Gamma*) = -0.5107 I^0.5 / (1 + C I^0.5)
C = 1 + 0.055q exp(-0.023I^3)
```

For mixed electrolytes, the app first calculates the pure cross-pair reduced
activity coefficient `Gamma^o` at the total ionic strength of the mixed
solution. The reduced coefficients are then combined with Meissner's weighted
logarithmic rule:

```text
V_ij = 0.5(z_i + z_j)^2 / (z_i z_j)

log10 Gamma_ij =
  [z_i sum_over_anions(I_n V_i,n log10 Gamma^o_i,n)
   + z_j sum_over_cations(I_m V_m,j log10 Gamma^o_m,j)]
  / [(z_i + z_j) I_T]
```

When all required cross-pair q values are available:

```text
gamma_mean,ij = Gamma_ij,mix^|z_i z_j|
```

The mean salt activity reported by the tab is:

```text
a_pm,ij = (m_i^nu_i m_j^nu_j)^(1/nu) gamma_mean,ij
```

The full anhydrous salt activity is also reported:

```text
a_ij = m_i^nu_i m_j^nu_j gamma_mean,ij^nu
```

Hydrate activities can be added later by multiplying the full salt activity by
`a_w^n`.

The embedded NiCl2 q value is fitted to the supplied 1.5 molal NiCl2 reference
point:

```text
gamma_pm(NiCl2, 1.5 m) = 0.684
q25(NiCl2) = 2.329
```

Water activity is estimated from the Gibbs-Duhem integral for each
hypothetical pure electrolyte line. Written in natural logarithms, the
implemented form is:

```text
-55.5 ln(a_w) = (2 / |z_i z_j|)
  [I + integral_0^I I dln(Gamma)]
```

The mixed water activity uses Meissner's `W_ij` weights and `r` correction:

```text
W_ij = 2 V_ij I_i I_j / I_T^2

log10(a_w,mix) = sum_i sum_j W_ij log10(a^o_w,ij) + r

r = 0.0156 [
  I_T / ((sum_m I_m)(sum_n I_n))
    sum_i sum_j W_ij I_i I_j / (z_i z_j)
  - sum_i I_i / z_i^2
  - sum_j I_j / z_j^2
]
```

where `a^o_w,ij` is the hypothetical pure-solution water activity for each
cross-pair calculated at the total ionic strength. The water-activity
calculation is a numerical implementation of the paper equation and should be
treated as a screening estimate, especially at high ionic strength.
