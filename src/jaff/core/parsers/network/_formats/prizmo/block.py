# ABOUTME: PRIZMO blocks and directives other than reactions and VARIABLES{}: FUNCTION{},
# ABOUTME: COOLING{}, PROTOTYPE[...]{} (recorded, reported) and DUMMY{} (declared species)

"""PRIZMO ``FUNCTION{}``, ``COOLING{}``, ``PROTOTYPE[...]{}``, ``DUMMY{}`` directives."""

from __future__ import annotations

import re
from typing import Any

from jaff.errors import ParserError

#: A Fortran function header inside a ``FUNCTION{}`` block (not its ``end function``).
_FUNCTION_RE = re.compile(
    r"^\s*(?!end\b)(?:[\w*,()]+\s+)*function\s+(?P<name>\w+)",
    re.IGNORECASE | re.MULTILINE,
)


class PrizmoUnsupportedBlock:
    """Handler of a PRIZMO block JAFF does not support: ``FUNCTION{}`` or ``COOLING{}``.

    PRIZMO pastes a ``FUNCTION{}`` block's Fortran functions into its rate
    module and a ``COOLING{}`` block's Fortran into its cooling.  JAFF has its
    own ways to define both (``.jfunc`` files and plugins), so the block is only
    recorded (in ``state["unsupported_blocks"]``) for
    :meth:`PrizmoParser.post_process` to report.  The engine hands the whole
    block to the handler as one record (:meth:`PrizmoParser.raw_block`).
    """

    name = "prizmo_block"
    priority = 25
    is_reaction = False

    global_re = re.compile(r"^\s*(?P<kind>FUNCTION|COOLING)\s*\{")

    def default_state(self) -> dict[str, Any]:
        return {"unsupported_blocks": []}

    def apply(self, line, nline, state, globals, file, logger) -> None:
        """Record the block: its kind, first line number and the functions it defines."""
        match = self.global_re.match(line)
        assert match is not None

        names = [m["name"] for m in _FUNCTION_RE.finditer(line)]
        state["unsupported_blocks"].append((match["kind"], nline, names))


class PrizmoPrototype:
    """Handler of a PRIZMO ``PROTOTYPE[template]{`` header, which JAFF ignores.

    A prototype block only tells PRIZMO's code generator to compute its
    reactions' rates, which share the template's form, as one vectorised Fortran
    array statement; it carries no physics.  The reactions inside are parsed as
    usual, with their temperature limits (which PRIZMO's array statement drops),
    and the closing ``}`` ends the block as any PRIZMO block.  The header's line
    is recorded (in ``state["prototypes"]``) for
    :meth:`PrizmoParser.post_process` to mention in one warning.
    """

    name = "prizmo_prototype"
    priority = 25
    is_reaction = False

    global_re = re.compile(r"^\s*PROTOTYPE\s*\[.*\]\s*\{\s*$")

    def default_state(self) -> dict[str, Any]:
        return {"prototypes": []}

    def apply(self, line, nline, state, globals, file, logger) -> None:
        """Record the header's line number."""
        state["prototypes"].append(nline)


class PrizmoDummy:
    """Handler of a PRIZMO ``DUMMY{A, B, ...}`` line: species no reaction uses.

    PRIZMO adds the listed species to its network so that code referring to
    them (its cooling functions) compiles.  JAFF adds them as ordinary species,
    under their own names, after the reaction species
    (:meth:`PrizmoParser.species`): their rate of change is zero, and their
    densities (``n_CO``, ...) are available to functions and plugins.  Names
    are normalised as in reactions (``E`` → ``e-``, ``HE`` → ``He``).  The
    names are collected in ``state["dummy_species"]``.
    """

    name = "prizmo_dummy"
    priority = 25
    is_reaction = False

    global_re = re.compile(r"^\s*DUMMY\s*\{")
    local_re = re.compile(r"^\s*DUMMY\s*\{(?P<names>[^{}]*)\}\s*$")

    def default_state(self) -> dict[str, Any]:
        return {"dummy_species": []}

    def apply(self, line, nline, state, globals, file, logger) -> None:
        """Collect the listed species names.

        Raises
        ------
        ParserError
            If the line does not close the list with ``}`` (PRIZMO, too, needs
            the whole list on one line).
        """
        match = self.local_re.match(line)
        if match is None:
            raise ParserError(
                "PRIZMO DUMMY{} must be on one line, e.g. DUMMY{H, H2, CO}",
                line,
                nline,
                file,
            )

        names = [n.strip() for n in match["names"].split(",") if n.strip()]
        state["dummy_species"].extend(_normalise(name) for name in names)


def _normalise(name: str) -> str:
    """A PRIZMO species name as JAFF writes it (``E`` → ``e-``, ``HE`` → ``He``)."""
    return "e-" if name == "E" else name.replace("HE", "He")
