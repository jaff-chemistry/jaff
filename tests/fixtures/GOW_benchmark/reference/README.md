# GOW single-zone test: initial conditions and run setup

Files: `equilibrium_chi0_10.txt`, `equilibrium_chi1_00.txt`, `equilibrium_chi10_00.txt`
(χ = 0.1, 1, 10): one row per n_H, the reference's equilibrium state as abundances per H
nucleus (`2H2` = 2 n(H2) / n_H); `T` in K. Used by `tests/e2e/test_gow_benchmark.py`.

Reference: `pdr/worktrees/testing-jaff/run/singlezone_gen.cpp` (Gong+17 `gow17`, CVODE dense).
Codes: Microphysics (`burn_cell_GOW_jaff*`, `inputs_GOW` + `burn_cell.H`), QUOKKA (`testGOW.cpp`),
FLASH and Python (`run_sweep_python.py` `initial_abundances()`). All codes use the same values.

## Sweep

| Quantity | Values |
|---|---|
| χ (FUV field, Draine units) | 0.1, 1, 10 |
| n_H (H-nucleus density, cm⁻³) | 10, 12.5, 15, 17.5, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 125, 150, 175, 200, 250, 300, 400, 500, 600, 700, 800, 900 |

78 cases (3 × 26). Each case starts from the same abundances per H nucleus, x_i = n_i / n_H.

## Element totals (per H nucleus, metallicity Z = 1)

| Element | x_tot |
|---|---|
| H | 1 |
| He | 0.1 |
| C | 1.6 × 10⁻⁴ |
| O | 3.2 × 10⁻⁴ |
| Si | 1.7 × 10⁻⁶ |

## Initial abundances x_i = n_i / n_H

Set values are the seeds. "derived" means the value comes from the element totals and charge neutrality.

| Species | Reference | Codes | Note |
|---|---|---|---|
| H⁺ | 1.0e-4 | 1.0e-4 | set |
| H₂ | 1.0e-10 | 1.0e-10 | set |
| H₂⁺ | 0 | 1.0e-40 | set |
| H₃⁺ | 2.681411e-7 | 2.681411e-7 | set |
| He⁺ | 1.450654e-8 | 1.450654e-8 | set |
| CO | 1.0e-7 | 1.0e-7 | set |
| C⁺ | 1.6e-4 | 1.599e-4 | reference sets C⁺ = x_C; codes derive C⁺ = x_C − C − CO − HCO⁺ − CHₓ |
| C | −1.0e-7 | 1.0e-40 | reference: derived as x_C − C⁺ − CO − HCO⁺ − CHₓ (slightly negative at t = 0); codes: set |
| HCO⁺ | 0 | 1.0e-40 | set |
| CHₓ | 0 | 1.0e-40 | set |
| OHₓ | 0 | 1.0e-40 | set |
| O⁺ | 0 | 1.0e-40 | set |
| Si⁺ | 0 | 1.0e-40 | set |
| H | 0.9998991953767 | 0.9998991953767 | derived: 1 − H⁺ − 2H₂ − 2H₂⁺ − 3H₃⁺ − CHₓ − OHₓ − HCO⁺ |
| He | 0.09999998549346 | 0.09999998549346 | derived: x_He − He⁺ |
| O | 3.199e-4 | 3.199e-4 | derived: x_O − O⁺ − CO − HCO⁺ − OHₓ |
| Si | 1.7e-6 | 1.7e-6 | derived: x_Si − Si⁺ |
| e⁻ | 2.6028264764e-4 | 2.6018264764e-4 | derived: sum of the ions |

The codes evolve every species as absolute number densities n_i = x_i n_H. The reference evolves only the
non-ghost species; at every RHS call it rebuilds H, He, C, O, Si and e⁻ from the totals.

The two sets of starting values differ by 1e-7 in C/C⁺ (and therefore e⁻). This does not affect the result:
the equilibrium depends only on the element totals and the parameters, which are the same in both. The codes
agree with the reference to ~1e-14.

## Known difference below 100 K

Athena++ evaluates the H₂–electron cooling fit of Glover (2015, Appendix A1) at all T < 500 K, but
it is valid for 100 < T < 500 K and diverges below (10^49 at 20 K). The network sets the term to 0
below 100 K. Equilibria colder than 100 K therefore differ from this reference by up to 7.4e-8 in T
and 4.5e-7 in the abundances (HCO⁺).

## Temperature

| | Reference | Codes |
|---|---|---|
| T₀ | 100.0036 K | 100 K |

The reference sets its energy variable to E = T Cv with T = 100 K and x_e = 3e-4 in Cv. It then evaluates T
with the actual x_e (2.6028e-4), which gives T₀ = 100.0036 K. The codes start at exactly 100 K. Like the
abundance differences, this does not affect the equilibrium.

## Physical parameters

| Parameter | Value |
|---|---|
| A_V | 0 (no attenuation; all photo rates and PE heating scale with χ) |
| CR ionisation rate ξ (`crate`) | 2 × 10⁻¹⁶ s⁻¹ |
| Dust-to-gas ratio (`d2g`) / Z_d, Z_g | 0.01 / 1, 1 |
| Velocity gradient (`gradv`) | 9 × 10⁻¹⁴ s⁻¹ (3 × 3 × 10⁻¹⁴) |
| Velocity dispersion (`vdisp`) | 2.1213203435596424 × 10⁵ cm s⁻¹ (3 km s⁻¹ / √2) |
| Column densities N_H, N_H₂, N_C, N_CO | 0 (single zone at the cloud face: no self-shielding beyond the zero-column factors) |
| H₂ grain formation | constant 3 × 10⁻¹⁷ (reference `SetkgrH2(true)`) |
| Grain-assisted recombination factor | 1 |

## Integration

| | Reference | Codes |
|---|---|---|
| Integrator | CVODE (dense, BDF, max order 3) | Microphysics VODE, QUOKKA Rosenbrock (rodas5p), FLASH DLSODES, Python scipy Radau |
| rtol / atol | 1e-12 / 1e-20 | 1e-12 / 1e-20 |
| End time | runs until in equilibrium (see below), 9.5e12 – 8.1e14 s | 7e20 s (stored data trimmed to t ≤ 1e15 s); plots read the last row with t ≤ 1e15 s |

The reference driver (`CvodeDense::SolveEq`) integrates in intervals that double in length. The first
interval is at least 3.16e12 s. It stops when the relative change of every species above 1e-19 over one
interval is below rtol × 10 = 1e-11, with a cap at tmax/16 = 3.95e15 s. Every case converged before the cap.

End time of each reference case (new_reference build), in s:

| n_H | χ = 0.1 | χ = 1 | χ = 10 |
|---|---|---|---|
| 10 | 1.99e14 | 4.01e14 | 8.06e14 |
| 12.5–17.5 | 9.80e13 | 4.01e14 (12.5), 1.99e14 (15, 17.5) | 8.06e14 |
| 20 | 9.80e13 | 1.99e14 | 4.01e14 |
| 25 | 4.74e13 | 1.99e14 | 4.01e14 |
| 30 | 4.74e13 | 9.80e13 | 4.01e14 |
| 40 | 4.74e13 | 9.80e13 | 1.99e14 |
| 50 | 4.74e13 | 4.74e13 | 1.99e14 |
| 60–70 | 2.21e13 | 4.74e13 | 1.99e14 |
| 80–90 | 2.21e13 | 4.74e13 | 9.80e13 |
| 100–125 | 2.21e13 | 2.21e13 | 9.80e13 |
| 150–200 | 2.21e13 | 2.21e13 | 4.74e13 |
| 250 | 2.21e13 | 9.48e12 | 4.74e13 |
| 300–500 | 2.21e13 | 9.48e12 | 2.21e13 |
| 600–900 | 2.21e13 | 9.48e12 | 9.48e12 |
