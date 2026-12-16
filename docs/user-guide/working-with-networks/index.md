---
description: "Inspect species, reactions and elements, and export a network."
tags:
    - User-guide
    - Network
icon: phosphor/graph
---

# Working with Networks

Once a network is loaded, JAFF exposes a rich set of attributes and methods for **inspecting species, reactions, and elements** — and for **exporting the network** in various formats.

```python
from jaff import Network

net = Network("networks/h_photoionization/h_photo.jet")

print(f"Label:     {net.label}")
print(f"Species:   {net.species.count}")
print(f"Reactions: {net.reactions.count}")
print(f"Elements:  {net.elements.count}")
```

<div class="grid cards" markdown>

- [:phosphor-flask: Network :octicons-arrow-right-24:{ .jaff-card-arrow }](network.md)

    The top-level class: constructor options, attributes and export methods.

    `Network` *Export* *Stoichiometry*
    { .jaff-pills }

- [:phosphor-sliders: Configuration :octicons-arrow-right-24:{ .jaff-card-arrow }](../configuration/index.md)

    The `[network]` settings, and how the configuration layers stack.

    `jaff.toml` `jaffgen.toml` *Plugins*
    { .jaff-pills }

- [:phosphor-dna: Species :octicons-arrow-right-24:{ .jaff-card-arrow }](species.md)

    Look up and filter species; mass, charge and composition.

    `Specie` `Species`
    { .jaff-pills }

- [:phosphor-atom: Elements :octicons-arrow-right-24:{ .jaff-card-arrow }](elements.md)

    The element catalogue derived from the species.

    `Elements` *Density matrix* *Truth matrix*
    { .jaff-pills }

- [:phosphor-lightning: Reactions :octicons-arrow-right-24:{ .jaff-card-arrow }](reactions.md)

    Filter reactions, check conservation and read rate expressions.

    `Reaction` `Reactions`
    { .jaff-pills }

- [:phosphor-function: Analysis mode :octicons-arrow-right-24:{ .jaff-card-arrow }](analysis.md)

    Numeric values for parameters, densities and functions, to evaluate rates.

    `net.analysis` *Evaluate*
    { .jaff-pills }

- [:phosphor-graph: Visualization :octicons-arrow-right-24:{ .jaff-card-arrow }](visualization.md)

    Graph and stoichiometry figures, coloured by rate or rate coefficient.

    `net.visualize` *Graph* *Matrix*
    { .jaff-pills }

- [:phosphor-terminal-window: jaffx CLI :octicons-arrow-right-24:{ .jaff-card-arrow }](jaffx.md)

    Inspect a network and export rate coefficients from the command line.

    `jaffx` *CLI*
    { .jaff-pills }

</div>
