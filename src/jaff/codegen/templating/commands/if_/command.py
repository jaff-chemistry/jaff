# ABOUTME: IF command: keep the directives and text up to its END only under a condition
# ABOUTME: The engine reads its body into blocks; the renderer decides what is expanded

from dataclasses import dataclass
from typing import Any, Self, Sequence

from ..base import Command


@dataclass(frozen=True)
class If(Command):
    """``IF [NOT] CONDITION``.

    Attributes:
        condition: Condition name, e.g. ``RADIATION``.
        negate: Whether the header has ``NOT``.
    """

    condition: str
    negate: bool = False

    @classmethod
    def from_items(cls, items: Sequence[Any]) -> Self:
        """Build from ``[condition]`` or ``["NOT", condition]``."""
        return cls(items[-1], len(items) == 2)
