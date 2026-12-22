# ABOUTME: PRIZMO arrow-notation reaction handler
# ABOUTME: Parses reactants -> products [tmin, tmax] rate lines

"""PRIZMO arrow-notation reaction handler."""

import re

from ......common import f90_convert
from ......errors import ParserError


#: Whole words of a rate that set the reaction type, checked in this order.
_TYPE_WORDS = (
    ("photo", "photo"),
    ("crate", "cosmic_ray"),
    ("av", "photo"),
    ("ntot", "3_body"),
)

#: The electron's spellings in PRIZMO networks.
_ELECTRON_NAMES = frozenset({"E", "e", "e-"})


def normalise_species(name: str) -> str:
    """A PRIZMO species name as JAFF writes it.

    The electron (``E``, ``e`` or ``e-``) becomes ``e-`` and ``HE`` becomes
    ``He`` (``HE+`` → ``He+``); any other name is kept, so ``NE`` is not read
    as an anion.

    Parameters
    ----------
    name : str
        One species name, without surrounding spaces.

    Returns
    -------
    str
        The normalised name.
    """
    return "e-" if name in _ELECTRON_NAMES else name.replace("HE", "He")


def strip_comment(text: str) -> str:
    """*text* without its end-of-line ``!`` comment, stripped of surrounding blanks.

    PRIZMO pastes rates and ``VARIABLES`` expressions into Fortran verbatim, where
    ``!`` starts a comment; neither can contain a ``!`` otherwise.

    Parameters
    ----------
    text : str
        A rate or variable expression, possibly followed by a comment.

    Returns
    -------
    str
        The part before the first ``!``.
    """
    return text.split("!", 1)[0].strip()


class PrizmoReaction:
    """PRIZMO arrow-notation reaction line handler."""

    name = "prizmo"
    priority = 40
    is_reaction = True

    #: A PRIZMO line: the arrow and the ``[tmin, tmax]`` bracket come before any comma
    #: (a comma first is a KROME line, e.g. with ``->`` in a trailing comment).
    global_re = re.compile(r"^(?!\s*[!#])[^,!#]*->[^,!#]*\[")

    #: PRIZMO's runtime settings that are JAFF symbols, matched as whole words
    #: in any case.  ``d2g`` (dust-to-gas mass ratio) has no JAFF symbol and
    #: stays a free parameter.
    RATE_REPS = {"user_cr": "crate", "user_av": "av"}
    _RATE_REPS_RE = re.compile(r"\b(" + "|".join(RATE_REPS) + r")\b", re.IGNORECASE)

    #: A photo rate: ``photo(lo, hi)``, ``PHOTO, lo[, hi]`` or a bare ``PHOTO``.
    photo_re = re.compile(r"^photo\s*(\(|,|$)", re.IGNORECASE)

    local_re = re.compile(
        r"^\s*"
        r"(?P<reactants>[\w\+\-\s]+)"
        r"\s*->\s*"
        r"(?P<products>[\w\+\-\s]+)"
        r"\s*\[\s*"
        r"(?P<tmin>[^,\]]*)?"
        r"\s*,?\s*"
        r"(?P<tmax>[^,\]]*)?"
        r"\s*\]\s*"
        r"(?P<rate>.*)"
        r"\s*$"
    )

    SPECIAL_MAP = {
        "GRAIN0": "_GRAIN",
        "GRAIN": "_GRAIN",
        "CR": "_CR",
        "CRP": "_CRP",
        "CRPHOT": "_CRPHOT",
        "PHOTON": "_PHOTON",
        "dummy": "_DUMMY",
    }

    def _species(self, name: str) -> str:
        """One species of a reaction as JAFF writes it (pseudo-species mapped)."""
        name = name.strip()

        return self.SPECIAL_MAP.get(name, normalise_species(name))

    def parse(self, line: str, nline: int, state: dict, file) -> dict:
        """Parse a PRIZMO-format reaction line into its reaction fields.

        Extracts reactants, products, optional temperature bounds, and rate
        expression from the ``R1 + R2 -> P1 + P2 [tmin, tmax] rate`` pattern.
        Applies species-name normalisation (:func:`normalise_species`) and
        exotic pseudo-species normalisation (``GRAIN0``/``GRAIN`` → ``_GRAIN``,
        ``CR`` → ``_CR``, ``PHOTON`` → ``_PHOTON``, ``dummy`` → ``_DUMMY``, ...),
        and converts PRIZMO's ``user_cr``/``user_Av`` settings to ``crate``/``av``.
        An end-of-line ``!`` comment is dropped from the rate (the source line
        keeps it).  Fortran exponent notation (``5.5d-29``) and ``dexp(`` are
        converted to Python via :func:`~jaff.common.f90_convert`.

        Raises
        ------
        ParserError
            If the line does not match the expected PRIZMO format.
        """
        local = self.local_re.match(line)
        if not local:
            raise ParserError("Invalid PRIZMO reaction detected", line, nline, file)

        reactants: str = local.group("reactants")
        products: str = local.group("products")
        tmin: str | None = local.group("tmin")
        tmax: str | None = local.group("tmax")
        rate: str = strip_comment(local.group("rate"))

        rr: list[str] = [self._species(r) for r in reactants.split(" + ")]
        pp: list[str] = [self._species(p) for p in products.split(" + ")]

        t_min: float | None = (
            float(tmin.strip().replace("d", "e")) if tmin and tmin.strip() else None
        )
        t_min = t_min if (t_min is not None and t_min > 0) else None

        t_max: float | None = (
            float(tmax.strip().replace("d", "e")) if tmax and tmax.strip() else None
        )
        t_max = t_max if (t_max is not None and t_max < 1e8) else None

        rate = self._RATE_REPS_RE.sub(lambda m: self.RATE_REPS[m[0].lower()], rate)

        # PRIZMO pastes the rate into Fortran verbatim, so it may use the ``d``
        # exponent marker (``5.5d-29``) and ``dexp(``.
        rate = f90_convert(rate)

        fields = {"reactants": rr, "products": pp, "tmin": t_min, "tmax": t_max}
        dust = self._dust(rr, pp, rate, line, nline, file)
        if dust is not None:
            return {**fields, **dust, "rate": "0.0", "line": line.strip()}

        if not rate:
            raise ParserError("PRIZMO reaction has an empty rate", line, nline, file)

        if self.photo_re.match(rate):
            rate = self._photo_placeholder(rate, line, nline, file)
            if "_PHOTON" not in rr:
                rr.append("_PHOTON")

        return {
            **fields,
            "rate": rate,
            "type": self._reaction_type(rate, rr),
            "line": line.strip(),
        }

    @staticmethod
    def _dust(
        rr: list[str], pp: list[str], rate: str, line: str, nline: int, file
    ) -> dict | None:
        """The type and metadata of a dust reaction, or ``None`` for any other.

        As in PRIZMO, a reaction with a ``DUST`` species is a dust reaction:
        freeze-out (``X -> X_DUST``, rate column ignored) or thermal evaporation
        (``X_DUST -> X``, rate column = binding energy in K, kept as the
        ``binding_energy`` metadata).  JAFF has no grain physics yet, so the
        caller sets their rate to 0; ``PrizmoParser.post_process`` reports them
        (the ``dust`` metadata flag).

        Raises
        ------
        ParserError
            If both sides hold a ``DUST`` species, or an evaporation's rate
            column is not a number.
        """
        in_reactants = any("DUST" in r for r in rr)
        in_products = any("DUST" in p for p in pp)
        if not (in_reactants or in_products):
            return None

        if in_reactants and in_products:
            raise ParserError(
                "Unknown PRIZMO dust reaction: DUST species on both sides",
                line,
                nline,
                file,
            )

        if in_products:
            return {"type": "freeze", "metadata": {"dust": True}}

        try:
            binding_energy = float(rate)
        except ValueError:
            raise ParserError(
                "PRIZMO dust evaporation needs its binding energy (K) as the rate",
                line,
                nline,
                file,
            ) from None

        return {
            "type": "desorption_thermal",
            "metadata": {"dust": True, "binding_energy": binding_energy},
        }

    @staticmethod
    def _photo_placeholder(rate: str, line: str, nline: int, file) -> str:
        """Turn a photo rate into the placeholder ``prizmo_photo(lo, hi)``.

        Accepts ``photo(lo, hi)``, ``PHOTO, lo[, hi]`` and a bare ``PHOTO``; a
        missing band edge defaults to ``1e99``.  ``PrizmoParser.post_process``
        later replaces the placeholder with ``photorates(n, lo, hi)``.

        Raises
        ------
        ParserError
            If a band edge is not a number.
        """
        match = re.match(r"(?i:photo)\s*\((.*?)\)", rate)
        if match:
            args = [a.strip() for a in match.group(1).split(",") if a.strip()]
        else:
            args = [a.strip() for a in rate.split(",")[1:] if a.strip()]

        band: list[float] = []
        for arg in (args + ["1e99", "1e99"])[:2]:
            try:
                band.append(float(arg.replace("d", "e")))
            except ValueError:
                raise ParserError(
                    f"Invalid photo band edge '{arg}'", line, nline, file
                ) from None

        return f"prizmo_photo({band[0]!r}, {band[1]!r})"

    @staticmethod
    def _reaction_type(rate: str, rr: list[str]) -> str:
        """Conclude the reaction type from the reactants, falling back to rate.

        Structural signals are checked first so the result survives custom
        auxiliary-function rates: a ``_PHOTON`` reactant -> ``"photo"``, a
        cosmic-ray pseudo-species (``_CR``/``_CRP``/``_CRPHOT``) ->
        ``"cosmic_ray"``, three or more real reactants -> ``"3_body"``. Only
        then is the rate inspected, for whole words only (``photo``/``av`` ->
        ``"photo"``, ``crate`` -> ``"cosmic_ray"``, ``ntot`` -> ``"3_body"``; so
        ``avgval`` sets nothing); otherwise ``"unknown"``.
        """
        if "_PHOTON" in rr:
            return "photo"
        if any(c in rr for c in ("_CR", "_CRP", "_CRPHOT")):
            return "cosmic_ray"
        if sum(1 for r in rr if not r.startswith("_")) >= 3:
            return "3_body"

        words = set(re.findall(r"\w+", rate.lower()))
        for word, rtype in _TYPE_WORDS:
            if word in words:
                return rtype

        return "unknown"


class PrizmoReactionFallback(PrizmoReaction):
    """Any other line with ``->``, tried after every format: it is reported as an
    invalid PRIZMO reaction (e.g. a missing ``[tmin, tmax]``) rather than skipped."""

    name = "prizmo_fallback"
    priority = 90

    global_re = re.compile(r"^(?!\s*[!#]).*->.*$")
