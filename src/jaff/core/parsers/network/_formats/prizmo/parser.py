# ABOUTME: PRIZMO parser: arrow-notation reactions and VARIABLES { } directives
# ABOUTME: Seeds temperature shorthand globals (t32, invtgas, ...)

"""PRIZMO parser: arrow-notation reactions + ``VARIABLES { }`` directives."""

import re

from sympy import Basic, parse_expr
from sympy.core.function import AppliedUndef

from ......errors import ParserError

from .._parser import Parser, register
from .._record import ParsedRecord, ParseResult
from .block import PrizmoDummy, PrizmoPrototype, PrizmoUnsupportedBlock
from .reaction import PrizmoReaction, PrizmoReactionFallback, strip_comment
from .vars import PrizmoVars


@register
class PrizmoParser(Parser):
    """Parses the PRIZMO arrow-notation format and its variables block."""

    name = "prizmo"
    priority = 30

    #: PRIZMO's temperature shortcuts, as ``compute_rates`` in its
    #: ``prizmo_rates.f90`` defines them (names lower-cased, as rates are); a
    #: ``VARIABLES{}`` entry of the same name overrides one.
    BASE_GLOBALS = {
        "te": "tgas * 8.617343e-5",
        "lnte": "log(te)",
        "invte": "1 / te",
        "invsqrte": "1 / sqrt(te)",
        "tgas32": "tgas / 300",
        "tgas14": "tgas / 1e4",
        "invtgas32": "1 / tgas32",
        "log_tgas": "log(tgas, 10)",
        "invtgas": "1 / tgas",
        "sqrtgas32": "sqrt(tgas32)",
        "sqrtgas": "sqrt(tgas)",
        "invsqrtgas32": "1 / sqrtgas32",
        "invsqrtgas": "1 / sqrtgas",
        "tgas32_m06": "tgas32**(-0.6)",
        "tgas32_m05": "tgas32**(-0.5)",
        "tgas32_m04": "tgas32**(-0.4)",
        "tgas32_m03": "tgas32**(-0.3)",
        "invtgas14_065": "1 / tgas14**0.65",
    }

    _COMMENT_LINE_RE = re.compile(r"^\s*[#!]\s*(?P<text>.*?)\s*$")
    """A whole-line comment: ``#`` (PRIZMO's own) or ``!`` (Fortran's)."""

    def __init__(self):
        self.handlers = [
            PrizmoUnsupportedBlock(),
            PrizmoPrototype(),
            PrizmoDummy(),
            PrizmoVars(),
            PrizmoReaction(),
            PrizmoReactionFallback(),
        ]
        #: Unsupported blocks found by :meth:`process`: ``(kind, nline, functions)``.
        self._unsupported_blocks: list[tuple[str, int, list[str]]] = []
        #: Lines of the ``PROTOTYPE[...]{`` headers found by :meth:`process`.
        self._prototypes: list[int] = []
        #: Species of the ``DUMMY{}`` lines found by :meth:`process`.
        self._dummy_species: list[str] = []

    def raw_block(self, line: str) -> str | None:
        """``}`` when *line* opens a ``FUNCTION{`` or ``COOLING{`` block (Fortran).

        Parameters
        ----------
        line : str
            A raw file line.

        Returns
        -------
        str | None
            ``"}"``, or ``None`` when *line* opens no such block.
        """
        return "}" if PrizmoUnsupportedBlock.global_re.match(line) else None

    def continuation(self, line: str) -> str | None:
        """The text of *line* before a trailing ``&``, if the statement goes on.

        As in Fortran, where PRIZMO pastes its rates, ``&`` may be followed by a
        ``!`` comment; a comment line never continues.

        Parameters
        ----------
        line : str
            A raw file line.

        Returns
        -------
        str | None
            *line* up to the ``&``, or ``None`` when it does not end in one.
        """
        if self.comment(line) is not None:
            return None

        text = strip_comment(line)

        return text[:-1] if text.endswith("&") else None

    def comment(self, line: str) -> str | None:
        """A ``#`` or ``!`` comment line, as a ``!`` end-of-line comment.

        Parameters
        ----------
        line : str
            A raw file line.

        Returns
        -------
        str | None
            ``"! <text>"``, or ``None`` when *line* is not a comment line.
        """
        match = self._COMMENT_LINE_RE.match(line)

        return f"! {match['text']}" if match else None

    def species(self) -> list[str]:
        """The species of the file's ``DUMMY{}`` lines, in order."""
        return list(self._dummy_species)

    def process(self, records) -> ParseResult:
        """Walk the PRIZMO bucket in file order.

        ``VARIABLES`` directives toggle the local ``parse_vars`` state and
        populate ``globals``; reaction lines are parsed into
        :class:`ParsedRecord` objects.
        """
        state = self._initial_state()
        globals_: dict = {k: parse_expr(v) for k, v in self.BASE_GLOBALS.items()}
        by_name = {h.name: h for h in self.handlers}
        reactions: list[ParsedRecord] = []

        for rec in records:
            handler = by_name[rec.format]
            if handler.is_reaction:
                fields = handler.parse(rec.line, rec.nline, state, self.file)
                reactions.append(
                    ParsedRecord(
                        **fields,
                        source_index=rec.source_index,
                        nline=rec.nline,
                        sub_order=rec.sub_order,
                    )
                )
            else:
                handler.apply(
                    rec.line, rec.nline, state, globals_, self.file, self.logger
                )

        self._unsupported_blocks = state["unsupported_blocks"]
        self._prototypes = state["prototypes"]
        self._dummy_species = state["dummy_species"]

        return ParseResult(reactions, globals_)

    def post_process(self, network) -> None:
        """Number photo reactions: ``prizmo_photo(lo, hi)`` → ``photorates(n, lo, hi)``.

        ``n`` is the reaction's 1-based position in
        ``network.reactions.with_type("photo")``, so every format numbers photo
        reactions the same way.  A photo reaction without the placeholder (e.g.
        one whose rate comes from a ``.jfunc`` ``chemRateCoeff``) leaves its number
        unused.

        Then reports the unsupported ``FUNCTION{}`` / ``COOLING{}`` blocks and dust
        reactions (rate 0 until JAFF has grain physics): a warning each, or an
        error when the network is ``strict``.  The ignored ``PROTOTYPE`` blocks
        get one warning, never an error.

        Raises
        ------
        ParserError
            If a placeholder is left in any of this parser's reactions, or the
            network is ``strict`` and has an unsupported block or dust reactions.
        """
        self._report_blocks(network)
        self._report_prototypes(network)
        self._report_dust(network)

        for n, rea in enumerate(network.reactions.with_type("photo"), start=1):
            rea.rate_segments.map_rates(lambda rate, n=n: self._number_photo(rate, n))

        for rea in network.reactions.with_format(self.name):
            exprs = [rea.rate.coefficient, *(seg.rate for seg in rea.rate_segments)]
            if any(self._placeholders(expr) for expr in exprs):
                raise ParserError(f"Unresolved photo placeholder in {rea}")

    def _report(self, network, message: str) -> None:
        """Log *message* as a warning, or raise it if the network is strict.

        Raises
        ------
        ParserError
            If the network is ``strict``.
        """
        if network.config.strict:
            raise ParserError(message, fname=self.file)

        network.logger.warning(message)

    #: What to use instead of each unsupported block kind.
    _BLOCK_HINTS = {
        "FUNCTION": "define its functions in a .jfunc file or a plugin",
        "COOLING": (
            "add the cooling as a heatingCoolingRate function in a .jfunc file or "
            "a heating_cooling_rate plugin"
        ),
    }

    def _report_blocks(self, network) -> None:
        """Report each unsupported block (see :meth:`_report`)."""
        for kind, nline, names in self._unsupported_blocks:
            functions = f" defining {', '.join(names)}" if names else ""
            self._report(
                network,
                f"PRIZMO {kind}{{}} block at line {nline}{functions} is not "
                f"supported and is skipped: {self._BLOCK_HINTS[kind]}",
            )

    def _report_prototypes(self, network) -> None:
        """Warn once about the ignored ``PROTOTYPE[...]{`` blocks (never an error)."""
        if not self._prototypes:
            return

        lines = ", ".join(map(str, self._prototypes))
        network.logger.warning(
            f"PRIZMO PROTOTYPE[...] blocks ignored (lines {lines}): they only vectorise "
            "PRIZMO's Fortran. Their reactions are parsed as written, keeping their "
            "temperature limits, which PRIZMO drops inside prototype blocks"
        )

    def _report_dust(self, network) -> None:
        """Warn about this parser's dust reactions, or raise if the network is strict.

        Raises
        ------
        ParserError
            If the network is ``strict`` and has dust reactions.
        """
        dust = [
            rea.verbatim
            for rea in network.reactions.with_format(self.name)
            if rea._metadata.get("dust")
        ]
        if not dust:
            return

        message = (
            "JAFF has no grain physics yet: these PRIZMO dust reactions have rate 0:\n"
            + "\n".join(f"  {verbatim}" for verbatim in dust)
        )
        self._report(network, message)

    @staticmethod
    def _placeholders(expr) -> list:
        """The ``prizmo_photo(lo, hi)`` calls in *expr*."""
        if not isinstance(expr, Basic):
            return []

        return [f for f in expr.atoms(AppliedUndef) if f.func.__name__ == "prizmo_photo"]

    @classmethod
    def _number_photo(cls, expr, n: int):
        """Replace every placeholder in *expr* with ``photorates(n, lo, hi)``."""
        # Local import: a module-level one would cycle via jaff.core.network.
        from .....network import NetworkSymbols

        placeholders = cls._placeholders(expr)
        if not placeholders:
            return expr

        return expr.xreplace(
            {f: NetworkSymbols.photorates(n, *f.args) for f in placeholders}
        )
