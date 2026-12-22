# ABOUTME: PRIZMO blocks JAFF does not support (FUNCTION{} functions, COOLING{} cooling):
# ABOUTME: recorded during parsing, reported by PrizmoParser.post_process

"""PRIZMO ``FUNCTION{ }`` / ``COOLING{ }`` blocks (directive): recorded, not used."""

from __future__ import annotations

import re
from typing import Any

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
