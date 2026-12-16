---
tags:
    - User-guide
    - Network
---

# KIDA Format

**Source:** [KIDA, the KInetic Database for Astrochemistry](https://kida.astrochem-tools.org/).
**References:** Wakelam et al. [2012, ApJS 199, 21](https://arxiv.org/abs/1201.5887)
(the database and its rate formulas), [2015, ApJS 217, 20](https://arxiv.org/abs/1503.01594)
(kida.uva.2014) and [2024, A&A 689, A63](https://doi.org/10.1051/0004-6361/202450606)
(kida.uva.2024, bundled as `networks/kida_uva_2024`).

KIDA is a database of rate coefficients; a KIDA *network* such as kida.uva.2024 is
**a selection of its reactions** written as a fixed-width table. The database stores
numbers and a formula index, not code: what a row's rate coefficient is comes from
the code the network was made for. kida.uva.2024 was released with the
[Nautilus](https://pypi.org/project/nautilus-astrochem-code/) astrochemistry code
(Ruaud et al. 2016), and JAFF computes **every rate as Nautilus 2.1.4 does**, except
where Nautilus is wrong (see [Checked against Nautilus](#checked-against-nautilus)).

<!-- prettier-ignore -->
!!! warning "Columns are fixed-width, not just whitespace-separated"
    The reactant and product blocks are **read by character position**. Reactants
    occupy the first 34 columns and products the next 57; species names are
    padded with spaces to fit. Keep the column alignment of an existing KIDA
    file intact — adding or dropping spaces shifts the fields and misreads the
    reaction.

## Column layout

```text
R1 R2 R3 | P1 P2 P3 P4 P5 | α  β  γ  F  g  err  itype  Tmin  Tmax  formula  ID  n  rec
```

| Column           | Meaning                                                                    | Read by JAFF |
| ---------------- | -------------------------------------------------------------------------- | ------------ |
| `R1`–`R3`        | Reactants (columns 1–34)                                                   | yes          |
| `P1`–`P5`        | Products (columns 35–91)                                                   | yes          |
| `α`, `β`, `γ`    | Rate parameters; their meaning depends on `itype` and `formula`            | yes          |
| `F`, `g`, `err`  | Uncertainty: factor `F`, its temperature dependence `g`, distribution type | no           |
| `itype`          | Reaction type (below)                                                      | yes          |
| `Tmin`, `Tmax`   | Temperature range of validity, K                                           | yes          |
| `formula`        | Rate formula (below)                                                       | yes          |
| `ID`             | Reaction number; rows sharing it are one reaction in several ranges        | no           |
| `n`              | Which of KIDA's values for this reaction the row is                        | no           |
| `rec`            | Expert rating: 1 none, 2 validated, 3 recommended                          | no           |

`CR`, `CRP` and `Photon` in the reactant columns become the pseudo-species `_CR`,
`_CRP` and `_PHOTON`.

## Rate coefficients

The rate law of a row comes from its `itype` for cosmic-ray and photo rows, and
from its `formula` for two-body rows:

| `itype` | Reaction                                      | `formula` | Rate coefficient                                               |
| ------- | --------------------------------------------- | --------- | -------------------------------------------------------------- |
| 1       | Direct cosmic-ray ionisation / dissociation   | 1         | `α · crate`                                                    |
| 2       | Cosmic-ray-induced photons (`CRP`)            | 1         | `α · crate · 2 n_H2 / n_H_nuc`                                 |
| 3       | UV photodissociation / ionisation (`Photon`)  | 2         | `α · chi · exp(−γ · av)`                                       |
| 4–8     | Two-body (4 bimolecular, 5 charge exchange, 6 radiative association, 7 associative detachment, 8 recombination) | 3 | Kooij: `α (tgas/300)^β exp(−γ/tgas)` |
| 4–8     |                                               | 4         | ionpol1: `α β (0.62 + 0.4767 x)`                               |
| 4–8     |                                               | 5         | ionpol2: `α β (1 + 0.0967 x + x² / 10.526)`                    |

with `x = γ √(300/tgas)`. `crate` is the cosmic-ray ionisation rate of H2
(Wakelam et al. 2012: "In the udfa, OSU, and KIDA networks ... ζ refers to molecular
hydrogen"), and `chi` the UV field in Draine (1978) units. The `CRP` factor is
Wakelam et al. (2012) eq. 7 with albedo ω = 0.5: `n(H2) / (n_H / 2)`, which is 1 in
fully molecular gas.

<!-- prettier-ignore -->
!!! note "`itype` wins over a contradicting `formula`"
    kida.uva.2024 has rows whose formula contradicts their `itype`: 14 `CRP` rows
    (itype 2) with formula 2 (photo; e.g. `CH3NCO + CRP`, with α = 4000 — as a photo
    rate it would be ~1e3 s⁻¹), 9 `Photon` rows with itype 2 and formula 1 (e.g.
    `HCCP`, `CH3O`) and 2 `Photon` rows with itype 3 and formula 1 (`HCCS`, `HC3S`).
    Like Nautilus (`ode_solver.f90` lines 1090, 1518, 1540), **JAFF takes the rate law**
    of a formula 1 or 2 row from its `itype`. The 9 `Photon` rows of itype 2 are
    thus cosmic-ray-induced rates of ~1e-26 s⁻¹, as in Nautilus.

Any other formula **keeps its own meaning**: formula `7` (and any formula not listed)
is a rate of `0.0`, to be given by a `chemRateCoeff<N>` function in an
[auxiliary function file](../auxiliary-functions.md), as `networks/GOW/GOW.jfunc`
does.

<!-- prettier-ignore -->
!!! warning "Not yet supported"
    itype 0 (gas–grain charge exchange, formula 0, e.g. `GRAIN- + C+`) and itypes
    10, 11 (H2 formation through the `XH` species) get a rate of `0.0`. Nautilus
    computes itype 0 as `α (tgas/300)^β` and itypes 10, 11 from the grain-to-gas
    number ratio; JAFF will follow.

### Ion–polar reactions (ionpol1, ionpol2)

An ion reacting with a polar molecule does so at the Langevin rate `β` times a
factor of `x`, the ratio of the dipole to the polarisation energy (Su & Chesnavich
capture theory; Wakelam et al. 2012, eqs. 2–4): ionpol1 for `x ≥ 2` (cold),
ionpol2 for `x < 2` (warm). The two meet at `x = 2`, i.e. `T = 300 γ² / 4`, and
KIDA splits such a reaction there into two rows (kida.uva.2024 has 546): for
`HCl + C+` (γ = 2.34) an ionpol1 row for 10–412 K and an ionpol2 row for 413–800 K.
They are **one continuous curve**.

## Temperature ranges

KIDA writes `-9999` and `9999` for a bound that is "not relevant" (kida.uva.2024
readme). JAFF reads them as **no bound**:

- a `Tmin` of zero or below (e.g. `-9999`) means **no lower bound**;
- a `Tmax` of exactly `9999` means **no upper bound**, **unless** another range of the
  same reaction starts above this row's `Tmin`: then `9999` is a real bound (e.g.
  `3000–9999` followed by `10000–20000`);
- every other `Tmax`, including values above `9999` (`15000`, `30000`), is **a real
  bound**.

Outside a reaction's ranges the rate is **held at the nearest bound**
(`t_cutoff = "clip"`, the default; KIDA advises against extrapolating), and
between two adjacent ranges (KIDA's bounds are integers, so `412` and `413` leave a
1 K gap) it is **interpolated linearly**. See
[`t_cutoff`](../../configuration/reference.md) to extrapolate or zero instead.

## Duplicate rows

kida.uva.2024 repeats 21 reactions with the same range under a different `ID`
(e.g. `CS2+ + H → H+ + CS2`, IDs 7391 and 7402; `CNCN + H3+`, IDs 7462 and 7464 with
different values). JAFF **keeps one of each** by
[`duplicate_policy`](../../configuration/reference.md).

## Checked against Nautilus

`tests/e2e/test_kida_nautilus_rates.py` **compares the rate coefficient** of every
reaction of `networks/kida_uva_2024`, at 8 temperatures from 5 K to 20 000 K, with
the one Nautilus 2.1.4 computes (relative tolerance 1e-12). The reference table,
`tests/fixtures/kida/nautilus_rates.csv.gz`, is made by

```bash
uv run --extra dev python -m jaff._utils.nautilus_kida_rates
```

which downloads Nautilus from PyPI (sha256-checked), compiles its own rate routines
with `gfortran` and runs them on the network (gas phase, fixed conditions).

Where Nautilus is wrong, **JAFF does not follow it**; these cases are left out of the
comparison and JAFF is checked against the KIDA documentation instead:

| Case | Nautilus | JAFF |
| ---- | -------- | ---- |
| Split ionpol1/ionpol2 reaction below its lowest range (e.g. `HCl + C+` at 5 K) | ionpol2 formula with the ionpol1 row's γ (`ode_solver.f90:1236-1256`): 2.65× too fast for `HCl + C+` | ionpol1 row at its `Tmin` |
| 9999 K or more outside every range of a split reaction | no row chosen, rate 0 (its distance arrays start at 9999, `ode_solver.f90:1103-1147`) | nearest row at its bound |
| Above 9999 K, bound "not relevant" | holds the rate at 9999 K | no bound |
| In the 1 K gap between two ranges | value at the nearest bound | linear interpolation |
| ionpol2 rows | constants `0.0967`, `10.526` in single precision: error ~1e-8 | constants as written (compared with tolerance 1e-7) |
| The 21 duplicate rows | counts both rows | keeps one (`duplicate_policy`) |
