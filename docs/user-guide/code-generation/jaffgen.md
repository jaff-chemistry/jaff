---
tags:
    - User-guide
    - Code-generation
---

# jaffgen

`jaffgen` is JAFF's command-line entry point for the **full code-generation
pipeline**. It gathers a set of [template files](template-syntax.md), loads a
chemical reaction network, runs the
[template engine](template-syntax.md) over each file, and writes the generated
source into an output directory.

```bash
jaffgen --network <file> [options]
```

---

## How it works

A `jaffgen` run is five phases:

1. **Resolve configuration** — merge a
   [`jaffgen.toml`](../configuration/index.md) (or the one `--template`
   bundles) and the command line (see [below](#configuration-priority)), and
   check the `[jaffgen]` section.
2. **Load the network** — exactly one `Network`: it merges the run's
   `[network]` settings over its own `jaff.toml` and validates them.
3. **Gather template files** — from `--indir`, `--files`, and `--template`.
   These **combine** — a single run can pull from all three. A
   `jaffgen.toml` and the [template functions](#template-functions) file are
   set aside: neither is rendered nor written.
4. **Generate** — run [`TemplateParser`](template-syntax.md) on every gathered
   file and write the result to a new [run folder](#run-folders) in
   `--outdir`, preserving each file's path relative to its source directory,
   together with any data tables
   ([`[[jaffgen.table]]`](../configuration/data-tables.md), shielding tables).
5. **Record** — write the run's whole config to `config.toml` in the run folder.

The mental model: _jaffgen is the template engine driven over a file set with
one loaded network behind it._

---

## Input sources

The three input flags are **additive**, not exclusive:

| Flag         | Adds                                                          |
| ------------ | ------------------------------------------------------------- |
| `--indir`    | Every file in a directory (recursive), keeping its structure  |
| `--files`    | Specific individual files                                     |
| `--template` | A built-in collection from `templates/<name>/`                |

For `--template`, every file in the template's folder is rendered, keeping its
path relative to the folder; files without `$$JAFF` directives (a solver's
driver, its Makefile, bundled library sources) **come out unchanged**.

A `$label$` in a file or folder name (of `--indir` or `--template` files) becomes
**the network label**, so a template can name folders after the network:
`units/$label$/rates.f90` is written as `units/GOW/rates.f90` for the GOW network.

---

## Template functions

A template can produce text no built-in command does with
[`$$JAFF CALL`](template-syntax.md#call): the named function comes from a file
called exactly `jaffgen_template_functions.py`, next to the templates.

- **Found among all input files.** jaffgen looks for the file in everything it
  gathered: the `--template` folder, `--indir` (at any depth) and `--files`.
  More than one is an error that lists them.
- **Never written.** The file is not copied to the run folder.
- **Run lazily, once.** Finding the file does not run it. The first
  `$$JAFF CALL` checked runs it, and every template of the run shares the
  result; a run without `CALL` never runs it.

```text
my_solver/
├── jaffgen_template_functions.py   # @jaffgen_function functions
├── init.cpp                        # uses $$JAFF CALL
└── rates.cpp
```

```bash
jaffgen --network networks/GOW/GOW.jet --indir my_solver/ --outdir output/
```

!!! warning "The functions file is code"
    `jaffgen_template_functions.py` is **ordinary Python that jaffgen runs** when
    a template uses `$$JAFF CALL`. Only render templates you trust.

---

## Arguments

### Network and network options

| Argument       | Description                                                                        |
| -------------- | ---------------------------------------------------------------------------------- |
| `--network`    | Network file path **or** a built-in network name; required (CLI or `jaffgen.toml`) |
| `--network-config` | Path to another [`jaff.toml`](../configuration/index.md), merged over `<network_dir>/jaff.toml` |
| `--label`      | Override the network label (defaults to the file stem)                             |
| `--funcfile`   | Path to a `.jfunc` auxiliary file; `true` scans the network dir; `false` skips     |
| `--expand-nuclei` | `--expand-nuclei` / `--no-expand-nuclei` — expand `n_<element>_nuc` element-nucleus sums (default: on) |
| `--strict`     | `--strict` / `--no-strict` — fail (exit status 1, naming what was found) instead of warning when network validation finds a problem: unconserved mass or charge, sink/source species, missing recombinations, or isomers |
| `--duplicate-policy` | Resolve duplicate rate coefficients over the same temperature range: `preserve-first` (default), `preserve-last`, or `error` |

When `--network` is a built-in network name (a sub-directory of `networks/`),
it resolves to the single `.jet` file inside that directory — the directory
must contain exactly one. **A built-in name takes precedence** over a same-named
path on disk. jaffgen forwards the resolved absolute path to `Network`, which
performs this resolution.

### Output

| Argument   | Description                                                           |
| ---------- | --------------------------------------------------------------------- |
| `--outdir` | Output directory; each run writes into a new [run folder](#run-folders) in it (created if absent; defaults to `<repo>/generated/`) |
| `--echo`   | `--echo` / `--no-echo` — copy `$$JAFF` directives into the output as comments (default: on; overrides `echo` in `jaffgen.toml`) |

### Input sources

| Argument     | Description                                             |
| ------------ | ------------------------------------------------------- |
| `--indir`    | Directory of template files                             |
| `--files`    | One or more individual template files (comma-separated: `a.txt,b.txt`) |
| `--template` | Built-in template collection name                       |

### Configuration file

| Argument   | Description                                                                                                  |
| ---------- | ------------------------------------------------------------------------------------------------------------ |
| `--config` | Path to a [`jaffgen.toml`](../configuration/index.md); without it, a `jaffgen.toml` bundled with `--template` is used |
| `--set`    | `--set key.path=value` (repeatable) — set any [config key](../configuration/reference.md), e.g. `--set network.reactions.t_cutoff=clip`; wins over the other options |

---

## Configuration priority

Each setting is resolved **highest-wins**:

1. `--set key.path=value` items
2. Other command-line options (e.g. `--network`, `--strict`)
3. [`jaffgen.toml`](../configuration/index.md) value (from `--config`, or bundled with the template)
4. `--network-config`, if given
5. The network's `jaff.toml`
6. The config defaults

Paths taken from a config file are resolved **relative to that file's
directory**; paths given on the CLI are resolved relative to the current
directory. Each option sets one config key; see the
[option table](../configuration/index.md#from-the-command-line).

The run folder also receives `config.toml`: the run's whole config after
merging, every key and default included — **an exact record of what the run used**,
loadable again with `--config`. It records the output directory actually used,
the default one included, not the run folder, and `output_subfolder`, so a rerun
from it lays its files out the same way (a new timestamped folder next to this
one, by default). (The `jaffgen.toml` itself is not copied.)

### Run folders

By default each run writes into a new folder in the output directory, named
`<network>_<template>_<YYYYmmdd-HHMMSS>`, so **earlier runs are never
overwritten**:

```text
output/
├── GOW_microphysics_20261031-101500/
└── GOW_microphysics_20261031-103012/
```

- `<network>` is the network's [`label`](../configuration/index.md) (by
  default the network file's name without its extension).
- `<template>` is the `--template` name; without one, the `--indir` folder's
  name; with only `--files`, `custom`.
- Characters other than letters, digits, `_`, `.` and `-` become `_`.
- A second run in the same second gets `-2` appended (then `-3`, ...).

The last log line names the run folder ("Generated files can be found at ...").

To write elsewhere, set `output_subfolder` in the `[jaffgen]` table of
`jaffgen.toml`:

```toml
[jaffgen]
output_dir = "build"
output_subfolder = "none"   # "timestamped" (default) | "named" | "none"
```

| `output_subfolder` | Files are written to                              |
| ------------------ | ------------------------------------------------- |
| `"timestamped"`    | `build/<network>_<template>_<YYYYmmdd-HHMMSS>/`   |
| `"named"`          | `build/<network>_<template>/`                     |
| `"none"`           | `build/` itself                                   |

With `"named"` or `"none"` the folder may already exist: it is **written in
place**. Files of the same name (the rendered files, `config.toml`, tables) are
overwritten and logged as such; every other file is kept, **nothing is deleted**.
For a one-off run, `--set jaffgen.output_subfolder=none` does the same.

---

## Examples

### Generate from a template directory

```bash
jaffgen \
    --network networks/GOW/GOW.jet \
    --indir   templates/           \
    --outdir  output/
```

For predefined networks, the folder name can also be passed as the network

```bash
jaffgen \
    --network GOW                  \
    --indir   templates/           \
    --outdir  output/
```

### Process specific files

The language of each file **comes from the file itself**: a `$$JAFF LANG <language>`
line, or else its extension (see
[Template syntax](template-syntax.md)). Files named here with an extension JAFF
knows, such as `.cpp`, need nothing extra:

```bash
jaffgen \
    --network networks/GOW/GOW.jet \
    --files   rates.cpp,odes.cpp   \
    --outdir  output/
```

### Use a built-in template collection

```bash
jaffgen \
    --network  networks/GOW/GOW.jet \
    --template microphysics         \
    --outdir   output/
```

<!-- prettier-ignore -->
!!! note "Templates that bundle build files"
    The `microphysics` collection ships non-source files (e.g. `Make.package`
    and an extension-less `_parameters`) alongside its `.cpp`/`.H` templates.
    Files with no `$$JAFF` directives and no known extension (a `Makefile`,
    `CMakeLists.txt`, a `.toml`) are **copied unchanged**. A file that does contain
    directives names its language with a `$$JAFF LANG` line (and, if needed, a
    `$$JAFF COMMENT` token for echoed directives), as `_parameters` does.

### Combine a template collection with custom files

```bash
jaffgen \
    --network  networks/GOW/GOW.jet \
    --template microphysics         \
    --files    custom_rhs.cpp       \
    --outdir   output/
```

### Drive everything from a config file

A `jaffgen.toml` can carry the network, inputs, output, and radiation settings, so
the command collapses to:

```bash
jaffgen --config jaffgen.toml
```

A bundled template can even **supply its own config**. The `microphysics` collection
ships a `jaffgen.toml` with a `[network.radiation]` block, so `--template microphysics`
uses it and turns on photochemistry without any extra flags. See the
[configuration reference](../configuration/reference.md) for every key.

---

## Built-in templates

Collections live under `templates/` at the repository root. List them with:

```bash
ls templates/
```

### The `quokka` template

`quokka` writes one header, `network.hpp`, for the burner of
[Quokka](https://github.com/quokka-astro/quokka): a struct in `quokka::networks`
with the species, the radiation bands, the runtime parameters, `rhs` and `jac`.

```bash
jaffgen --config jaffgen.toml --network my_network.jet --template quokka \
    --outdir src/networks/my_network --set jaffgen.output_subfolder=none
```

- **The network's `label` names the struct**, so it must be a C++ identifier, e.g.
  `label = "PhotoionizationHCaseB"` in `[network]`.
- With a [`[network.radiation]`](../configuration/reference.md) table the header
  also integrates a photon density and a flux per band; set `mode = "nph"` and
  `c = "c_hat"`, the reduced speed of light in Quokka's burn state. Without one it
  is chemistry only.
- Every other free parameter of the network is read from `network.<name>` in
  Quokka's inputs, and **a missing one stops the run**.
- If the network calls [table functions](table-interpolation.md), the header
  includes `tables.hpp`, which you write next to it (in `quokka::networks`).

Three `[network]` keys change the header:

```toml
[network]
state_variables = { G0 = "G0", rho_gas = "rho" }
cooling_jacobian = "numerical"
analytic_jacobian = true
```

- **`state_variables`** are free symbols read from the burn state in every cell
  (`rho_gas` from `state.rho` above), not from the inputs. A list, `["G0"]`, reads
  each from the member of the same name.
- **`cooling_jacobian = "numerical"`** leaves the heating and cooling not tied to a
  reaction (`heatingCoolingRate` and its plugins) out of the symbolic Jacobian; `jac` adds its
  derivatives by forward differences. Use it when that term has table lookups,
  `Max` or `Piecewise`. The term must not depend on the radiation field.
- **`analytic_jacobian = false`** generates no `jac`: set
  `Microphysics_Traits::analytic_jacobian = false` in the problem.
