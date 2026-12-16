---
tags:
    - Introduction
icon: phosphor/house
---

# JAFF

<div align="left" markdown>
<div style="display: flex; align-items: center;">
    <picture>
        <source srcset="assets/brand/jaff-mark.svg" media="(prefers-reduced-motion: reduce)">
        <img class="jaff-logo" src="assets/brand/jaff-mark-animated.svg" alt="JAFF Logo" width="60" style="margin-right: 20px;">
    </picture>
    <div>
    <strong>Just Another Fancy Format</strong>
    <br>
    <em>An astrochemical network parser and multi-language code generator</em>
    </div>
</div>

---

<!--## Welcome to JAFF-->

JAFF is a comprehensive library for working with astrochemical reaction networks. It provides a **unified interface** for parsing multiple network formats, analyzing chemical species and reactions, and generating optimized code for numerical simulations in multiple programming languages: `C`, `C++`, `Fortran`, `Python`, `Rust`, `Julia`, and `R` and is the first automated code generator capable of **treating photo-chemistry explicitly**.

<div class="grid cards jaff-features" markdown>

- :phosphor-atom: **Multi-format support**

    Parses five network formats and detects which one a file uses.

    *KIDA* *UDFA* *PRIZMO* *KROME* *UCLCHEM*
    { .jaff-pills }

- :phosphor-check-circle: **Validation and analysis**

    Checks that every reaction balances, and finds each species' elemental composition.

    *Mass* *Charge* *Composition*
    { .jaff-pills }

- :phosphor-code: **Code generation**

    Optimized rates, ODEs, Jacobians and fluxes, with optional CSE.

    *C* *C++* *Fortran* *Python* *Rust* *Julia* *R*
    { .jaff-pills }

- :phosphor-brackets-curly: **Template system**

    `$$JAFF` directives that fit the generated code to any simulation framework.

    `SUB` `REPEAT` `REPLACE` `DEFINE`
    { .jaff-pills }

</div>

---

## Quick Example

```python
from jaff import Network

# Load a chemical network
net = Network("networks/h_photoionization/h_photo.jet")

# Access species information
print(f"Network contains {net.species.count} species")
print(f"First species: {net.species[0].name}, mass: {net.species[0].mass} gm")

# Access reactions
rea = net.reactions["H + _PHOTON -> H+ + e-"]
print(f"Reactants: {', '.join(rea.reactants.names())}")
print(f"Products: {', '.join(rea.products.names())}")
```

```{ .text .output }
Network contains 3 species
First species: H, mass: 1.673773e-24 gm
Reactants: H, _PHOTON
Products: H+, e-
```

---

## Supported Network Formats

| Format      | Description                                          | Reference                                                            |
| ----------- | ---------------------------------------------------- | -------------------------------------------------------------------- |
| **KIDA**    | Kinetic Database for Astrochemistry                  | [A&A, 689, A63 (2024)](https://doi.org/10.1051/0004-6361/202450606)  |
| **UDFA**    | UMIST Database for Astrochemistry                    | [A&A, 682, A109 (2024)](https://doi.org/10.1051/0004-6361/202346908) |
| **PRIZMO**  | Protoplanetary disk chemistry evolution code         | [MNRAS 494, 4471 (2020)](https://doi.org/10.1093/mnras/staa971)      |
| **KROME**   | Library for astrophysical chemistry and microphysics | [MNRAS 439, 2386 (2014)](https://doi.org/10.1093/mnras/stu114)       |
| **UCLCHEM** | Gas-grain astrochemical code for Python modelling    | [AJ 154 38 (2017)](https://doi.org/10.3847/1538-3881/aa773f)         |

---

## What's Next?

<div class="grid cards" markdown>

- [:phosphor-rocket-launch: Getting started :octicons-arrow-right-24:{ .jaff-card-arrow }](getting-started/installation.md)

    Install JAFF and load your first network.

    *Installation* *Quickstart* *Examples*
    { .jaff-pills }

- [:phosphor-book-open: User guide :octicons-arrow-right-24:{ .jaff-card-arrow }](user-guide/designing-networks/index.md)

    Networks, reactions and species, and how to work with them.

    *Formats* *Species* *Reactions* *Configuration*
    { .jaff-pills }

- [:phosphor-brackets-curly: Code generation :octicons-arrow-right-24:{ .jaff-card-arrow }](user-guide/code-generation/index.md)

    Turn a network into solver code with templates.

    *Templates* `jaffgen` *7 languages*
    { .jaff-pills }

- [:phosphor-kanban: API reference :octicons-arrow-right-24:{ .jaff-card-arrow }](reference/index.md)

    Every class, function and module.

    `Network` `Reaction` `Codegen`
    { .jaff-pills }

</div>

---

## Community & Support

- **GitHub Issues**: Report bugs and request features at [github.com/jaff-chemistry/jaff/issues](https://github.com/jaff-chemistry/jaff/issues)
- **Contributing**: See our [Contributing Guide](development/contributing.md)

---

## Citation

If you use JAFF in your research, please cite [arXiv:2611.39206](https://arxiv.org/abs/2611.39206):

```bibtex
@article{sarkar+2026,
  title = {JAFF: Bridging astrochemical network formats, live photochemistry and multi-language code generation},
  author = {Anish Sarkar and James Watt and Mark R. Krumholz and Benjamin Wibking and ChongChong He and Tommaso Grassi and Piyush Sharda and Gijs Vermariën and Andrea Afruni and Alessandro Lupi and Brandt Gaches and Munan Gong and Stefano Bovino},
  journal = {The Open Journal of Astrophysics},
  note = {submitted},
  year = {2026},
  eprint = {2611.39206},
  archivePrefix = {arXiv},
  primaryClass = {astro-ph.GA},
  doi = {10.48550/arXiv.2611.39206},
  url = {https://arxiv.org/abs/2611.39206}
}
```

---

## License

JAFF is released under the [MIT License](about/license.md).

---

<!-- prettier-ignore -->
!!! tip "New to astrochemistry?"
    Check out our [Basic Concepts](getting-started/concepts.md) page to learn about chemical networks, reaction rates, and how JAFF can help your research.

<!-- prettier-ignore -->
!!! example "Ready to dive in?"
    Jump straight to the [Quick Start Guide](getting-started/quickstart.md) to start using JAFF in minutes!
