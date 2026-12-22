---
tags:
    - User-guide
    - Network
---

# PRIZMO Format

**Source:** [PRIZMO on GitHub](https://github.com/tgrassi/prizmo).
**References:** Grassi et al. [2020, MNRAS 494, 4471](https://doi.org/10.1093/mnras/staa971)
(the code) and Sellek et al. [2024, arXiv:2408.00848](https://arxiv.org/abs/2408.00848)
(its newer version).

PRIZMO advances the chemistry and temperature of protoplanetary-disc simulations. Its
Python preprocessor reads a network file and **writes Fortran code**: each rate is
pasted verbatim into a Fortran statement. A PRIZMO network is therefore a list of
reactions whose rates are Fortran expressions, with a few blocks for the preprocessor.
JAFF reads the reactions, their temperature limits and the `VARIABLES{}` block, and
reports the blocks it does not use (see [Differences from PRIZMO](#differences-from-prizmo)).

The bundled `h_photoionization`, `cie_h` and `h2form` networks and
`networks/demos/demo2.jet` are PRIZMO files.

## Reaction lines

```text
Reactant1 [+ Reactant2 ...] -> Product1 [+ Product2 ...]    [tmin, tmax]    rate_expression
```

- **The temperature range is mandatory**: leave it empty (`[]`) or leave either bound
  empty (`[, 300]`) for no limit. A `tmin` of zero or below and a `tmax` of `1e8` or
  above also mean no limit. A range covers `tmin <= Tgas < tmax`.
- **Species** are separated by ` + ` (spaces around the `+`). The electron is `E`,
  `e` or `e-`, and `HE` is read as `He`; other names are kept as written.
- **Rates are Fortran**: Fortran double-precision literals (`5.5d-29`) and `dexp(` are
  converted, as in `VARIABLES{}` and the temperature bounds. An empty rate is an error.

## Temperature shortcuts

Rates may use **PRIZMO's temperature shortcuts**, defined as in PRIZMO's
`prizmo_rates.f90` (names are case-insensitive; `Te` is in eV):

| Shortcut | Meaning | Shortcut | Meaning |
| -------- | ------- | -------- | ------- |
| `Te` | `Tgas * 8.617343e-5` | `invTgas` | `1 / Tgas` |
| `lnTe` | `log(Te)` | `sqrTgas` | `sqrt(Tgas)` |
| `invTe` | `1 / Te` | `invsqrTgas` | `1 / sqrt(Tgas)` |
| `invsqrTe` | `1 / sqrt(Te)` | `sqrTgas32` | `sqrt(Tgas32)` |
| `Tgas32` | `Tgas / 300` | `invsqrTgas32` | `1 / sqrt(Tgas32)` |
| `invTgas32` | `1 / Tgas32` | `Tgas32_m06`, `_m05`, `_m04`, `_m03` | `Tgas32**(-0.6)`, ... |
| `Tgas14` | `Tgas / 1e4` | `invTgas14_065` | `1 / Tgas14**0.65` |
| `log_tgas` | `log10(Tgas)` | | |

A `VARIABLES{}` entry of the same name overrides a shortcut. Other names, such as
KROME's `t32`, are not built in: define them in `VARIABLES{}`.

## Runtime settings

PRIZMO's runtime settings that have a JAFF symbol are **rewritten to it** (whole words,
any case):

| PRIZMO | JAFF | Meaning |
| ------ | ---- | ------- |
| `user_cr` | `crate` | Cosmic-ray ionisation rate (s⁻¹); its reactions get the type `cosmic_ray` |
| `user_Av` | `av` | Visual extinction (mag) |

`d2g`, PRIZMO's dust-to-gas mass ratio (default `1e-2`), has no JAFF symbol: it stays
a **free parameter** that you supply at run time.

## Temperature ranges

Outside its `[tmin, tmax]` range, a reaction's rate follows
[`t_cutoff`](../../configuration/reference.md#networkreactions), as for every format.
The default, `"clip"`, **holds the value at the nearest limit**; PRIZMO instead makes
the rate **zero** outside the range. To match PRIZMO, set `"zero"` in the network's
`jaff.toml`, for all reactions or for one (keyed by its serialised form, here
`H + CH -> C + H2`):

```toml
[network.reactions]
t_cutoff = "zero"

[network.reactions.reaction."CH.H__C.H2"]
t_cutoff = "zero"
```

Neither choice is right in general: a fit is unknown outside its range, so `"zero"`
can switch off a reaction that does happen and `"clip"` can keep one running where it
should not.

## Duplicate reactions

PRIZMO computes every line on its own, so two lines for the same reaction **add up**.
JAFF resolves two rates of the same reaction and mechanism over the same temperature
range by [`duplicate_policy`](../../configuration/reference.md#networkreactions),
whose default, `"preserve-first"`, **keeps the first** and warns. To match PRIZMO, set
`"sum"`:

```toml
[network.reactions]
duplicate_policy = "sum"
```

The bundled PRIZMO networks need it for He⁺ recombination, written as two fits
(`network.dat` lines 262–263): with the default, the second fit is dropped.

Lines of different mechanisms are separate reactions either way: `H -> H+ + E` by
`PHOTO` and by cosmic rays are two reactions. A reaction split over **separate
ranges** stays one reaction with a rate per range; between two ranges JAFF
interpolates, where PRIZMO's rate is 0.

## Comments and line continuation

A line starting with `#` is a comment. A `!` starts an **end-of-line comment** on a
reaction or `VARIABLES{}` line, as in Fortran; a `#` does so only at the start of a
line.

A line ending in `&` (optionally followed by a `!` comment) **continues on the next
line**, for reaction and `VARIABLES{}` lines alike. Blank lines inside the statement
are skipped, and comment lines inside it are kept as comments at its end:

```text
H + H -> H2    []    1d-17 * &
    # proportional to the gas temperature
    Tgas
```

Keep at least `reactants ->` on the first line: a statement split before the arrow is
an error, as is a `&` on the last line of the file.

## `VARIABLES{}` block

```text
VARIABLES{
    variable_name = expression
    ...
}
```

Variables can reference each other and the standard physical symbols (`tgas`, `av`,
etc.). Fortran double-precision literals (`1d0`, `3d2`) and `**` are **converted to
SymPy automatically**; an expression that still fails to parse is skipped with a
warning. Assignments outside the block are an error.

## Dummy species

A `DUMMY{...}` line lists **species that no reaction uses** but that the network
should contain:

```text
DUMMY{H, H2, H+, CO, O, O+}
```

PRIZMO needs them because its built-in cooling refers to fixed species (e.g. CO for
CO cooling). In JAFF they keep the densities of those species available to
[`.jfunc` functions](../auxiliary-functions.md) and plugins: with `DUMMY{CO}`, a
function can take `n_CO` even when CO is in no reaction.

- **Ordinary species**: each is added under its own name (`CO`, not a special form),
  after the reaction species, so the reaction species keep their indices. Names are
  normalised as in reactions (`E` → `e-`, `HE` → `He`).
- **Zero rate of change**: no reaction produces or destroys them, so their ODE is
  `0` and their density stays at its initial value. They are part of the state
  vector and of the generated code like any other species.
- **Already present**: a species that a reaction already uses, or that an earlier
  `DUMMY{}` listed, is not added again. Several `DUMMY{}` lines add up.
- **One line**: the list must be closed by `}` on the same line, as in PRIZMO;
  otherwise it is an error.

<!-- prettier-ignore -->
!!! warning "Strict networks reject them"
    With `strict = true`, the network checks report every dummy species as both a
    **sink and a source** (it appears in no reaction), which is an error. Load
    networks with dummy species without `strict`.

## Photoreactions

Photo reactions are specified with the `PHOTO` keyword (case-insensitive) as the rate.
It accepts an **optional photon-energy band** in eV, in any of these forms:

```text
H -> H+ + E    []    PHOTO, 13.60
H -> H+ + E    []    PHOTO, 13.60, 100.0
H -> H+ + E    []    photo(13.60, 100.0)
H -> H+ + E    []    PHOTO
```

The first value is **the lower band edge** (the photon energy threshold) and the second
the upper edge; a missing edge defaults to `1e99`. A `_PHOTON` pseudo-reactant is added
to the reaction. See [Photochemistry](../photochemistry.md) for how the band is used.

## Dust reactions

As in PRIZMO, a reaction with a `DUST` species (an ice, e.g. `CO_DUST`) is a dust
reaction: **freeze-out** `CO -> CO_DUST []` (the rate column is ignored) or **thermal
evaporation** `CO_DUST -> CO [] 1390.` (the rate column is the binding energy in K).
They get the types `freeze` and `desorption_thermal`.

<!-- prettier-ignore -->
!!! warning "No grain physics yet"
    JAFF does not compute dust rates yet: dust reactions load with **rate 0** and one
    warning lists them. With `strict = true` the warning is an error. A reaction with
    `DUST` species on both sides is an error.

## Prototype blocks

A `PROTOTYPE[template]{ ... }` block groups reactions whose rates share one form
(e.g. `VAR1_01 * Tgas32**(VAR2_01)`) so that PRIZMO's code generator computes them in
one vectorised Fortran statement. It is **only a speed hint**: JAFF ignores the header
with a warning (never an error, even with `strict = true`) and parses the reactions
inside as written. JAFF's own code generation shares the work between such rates
without a hint.

<!-- prettier-ignore -->
!!! note "Temperature limits are kept"
    PRIZMO's vectorised statement has no room for each reaction's
    `[tmin, tmax]` test, so PRIZMO **drops the temperature limits** of the reactions
    inside a prototype block. JAFF keeps them, as it does for every other reaction:
    a network that relies on PRIZMO's behaviour can differ outside those limits.

## Unsupported blocks

PRIZMO's blocks of Fortran code are **skipped with a warning** (an error with
`strict = true`):

- **`FUNCTION{ ... }`** (custom functions): define them in a
  [`.jfunc` file](../auxiliary-functions.md) or a plugin instead.
- **`COOLING{ ... }`** (custom cooling): add it as a `heatingCoolingRate` function in a
  `.jfunc` file or a `heating_cooling_rate` plugin instead.

Each block must be closed by a line holding only `}`.

## Differences from PRIZMO

Where JAFF reads a PRIZMO file differently from PRIZMO, on purpose:

| Case | PRIZMO | JAFF |
| ---- | ------ | ---- |
| Two lines for one reaction over the same range | rates added | first kept (`duplicate_policy = "preserve-first"`); `"sum"` matches PRIZMO |
| Gap between two ranges of one reaction | 0 | interpolated |
| Rate outside `[tmin, tmax]` | 0 | value at the nearest limit (`t_cutoff = "clip"`); `"zero"` matches PRIZMO |
| Reactions inside a `PROTOTYPE` block | temperature limits dropped | limits kept |
| `FUNCTION{}` block | Fortran pasted into the rate module | skipped with a warning (error if `strict`) |
| `COOLING{}` block | Fortran pasted into the cooling | skipped with a warning (error if `strict`) |
| Dust freeze-out and evaporation | grain-size-distribution and `exp(-E_b/T_d)` rates | rate 0 with a warning (error if `strict`) |
| `!` comment line inside a `&` continuation | breaks the statement | kept as a comment |
| `&` followed by a `!` comment | does not continue | continues |

## Example

```text
# custom variables can be defined this way
VARIABLES{
    invt  = 1d0 / Tgas
    t32   = Tgas / 3d2
    sqrtt = sqrt(Tgas)
}

H + O -> OH        [10, 1e4]    1.2e-10 * sqrtt   ! fit valid in its range
CO -> C + O        []           1.0e-10 * exp(-3.53 * av)
H -> H+ + E        []           PHOTO, 13.60
H + H + H -> H2 + H []          5.5d-29 / Tgas

# CO is in no reaction, but functions can use its density n_CO
DUMMY{CO}
```
