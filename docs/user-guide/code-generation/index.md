---
description: "Turn a network into C, C++, Fortran, Python, Rust, Julia or R with templates."
tags:
    - User-guide
    - Code-generation
icon: phosphor/code-block
---

# Code Generation

JAFF can turn any loaded network into ready-to-compile/run source files in C, C++, Fortran, Python, Rust, Julia, or R. The generation pipeline is **template-driven**: you write ordinary source files that contain special `$$JAFF` directives, and JAFF expands them into **network-specific code**.

<div class="grid cards" markdown>

- [:phosphor-textbox: Template syntax :octicons-arrow-right-24:{ .jaff-card-arrow }](template-syntax.md)

    The `$$JAFF` directive language for templates.

    `SUB` `REPEAT` `REDUCE` `REPLACE` `DEFINE`
    { .jaff-pills }

- [:phosphor-gear-six: Configuration file :octicons-arrow-right-24:{ .jaff-card-arrow }](../configuration/index.md)

    Configure `jaffgen` runs in `jaffgen.toml`.

    *Paths* *Templates* *Bands* *Tables*
    { .jaff-pills }

- [:phosphor-terminal-window: jaffgen CLI :octicons-arrow-right-24:{ .jaff-card-arrow }](jaffgen.md)

    Run the code-generation pipeline from the command line.

    `jaffgen` *Templates*
    { .jaff-pills }

- [:phosphor-chart-line: Table interpolation :octicons-arrow-right-24:{ .jaff-card-arrow }](table-interpolation.md)

    Lookup tables in rates and cooling, through to generated code.

    `interp` `_partial_N` `[[jaffgen.table]]`
    { .jaff-pills }

</div>
