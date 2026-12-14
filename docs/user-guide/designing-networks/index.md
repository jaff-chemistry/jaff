---
description: "Network file formats, .jfunc functions, photochemistry and dust."
tags:
    - User-guide
    - Network
icon: phosphor/pencil-ruler
---

# Designing Networks

This section covers everything you need to know to write and structure chemical reaction networks for JAFF.

<div class="grid cards" markdown>

- [:phosphor-file-text: Network formats :octicons-arrow-right-24:{ .jaff-card-arrow }](network-formats.md)

    Syntax, field layout and auto-detection for each supported format.

    *KIDA* *UDFA* *PRIZMO* *KROME* *UCLCHEM*
    { .jaff-pills }

- [:phosphor-stack: Predefined networks :octicons-arrow-right-24:{ .jaff-card-arrow }](predefined-networks.md)

    Networks bundled with JAFF, loaded by name.

    `GOW` `cie_h` `h2form` `kida_uva_2024`
    { .jaff-pills }

- [:phosphor-function: Auxiliary function files :octicons-arrow-right-24:{ .jaff-card-arrow }](auxiliary-functions.md)

    Custom rate coefficients and heating/cooling functions for a network.

    `.jfunc` `@var` `@function`
    { .jaff-pills }

- [:phosphor-sun: Photochemistry :octicons-arrow-right-24:{ .jaff-card-arrow }](photochemistry.md)

    Photodissociation and photoionisation, from cross-sections to the radiation field.

    *Cross-sections* *Bands* *Shielding*
    { .jaff-pills }

- [:phosphor-circle-dashed: Dust :octicons-arrow-right-24:{ .jaff-card-arrow }](dust.md)

    Optional grain photoelectric heating and dust attenuation of the radiation field.

    `chi_pe` *PE heating* *Attenuation*
    { .jaff-pills }

</div>
