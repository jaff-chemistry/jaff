# ABOUTME: Every kida.uva.2024 rate coefficient JAFF builds equals the one Nautilus 2.1.4
# ABOUTME: computes (tests/fixtures/kida/nautilus_rates.csv.gz), except where Nautilus errs

"""JAFF against Nautilus, the code kida.uva.2024 was released with.

The reference table is made by ``python -m jaff._utils.nautilus_kida_rates``,
which runs Nautilus's own rate routines on the bundled network.  Each JAFF
reaction is compared, at every temperature of the table, with the rows of its
KIDA ID, with ``pytest.approx(rel=1e-12, abs=0)``.

Two kinds of (ID, temperature) are not compared:

- :func:`_nautilus_differs`: Nautilus's result is wrong there and JAFF's is
  checked against the KIDA documentation by its own tests instead
  (``docs/user-guide/designing-networks/formats/kida.md`` lists them).
- :data:`OPEN_ISSUES`: JAFF's result is wrong there; an entry goes when its issue
  is fixed, and :func:`test_open_issues_still_differ` fails while an entry is
  no longer needed.
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict

import pytest

from jaff import Network
from tests._paths import FIXTURES_DIR, REPO_ROOT

TABLE = FIXTURES_DIR / "kida" / "nautilus_rates.csv.gz"
NETWORK = REPO_ROOT / "networks" / "kida_uva_2024" / "gas_reactions_kida.uva.2024.jet"

#: KIDA's "not relevant" temperature bound (Tmin -9999, Tmax 9999).
NOT_RELEVANT = 9999.0

#: Nautilus raises every rate coefficient below this to it (ode_solver.f90:2214).
NAUTILUS_FLOOR = 1.0e-50

#: Relative tolerance of ionpol2 (formula 5) rows: Nautilus writes the formula's
#: constants 0.0967 and 10.526 in single precision (no ``d0``,
#: ode_solver.f90:1214-1256), an error of ~1e-8; JAFF uses them as written.
IONPOL2_REL = 1.0e-7


def _rounded(row: dict) -> bool:
    """Whether the parser rounds one of the row's numbers (K4).

    The parser writes alpha, beta, gamma into the rate with 3 significant
    figures (``.2e``; gamma of a Kooij row with 2 decimals).
    """

    def changes(x: float, spec: str = ".2e") -> bool:
        return float(format(x, spec)) != x

    a, b, c = row["alpha"], row["beta"], row["gamma"]
    if row["itype"] in (1, 2):
        return changes(a)
    if row["itype"] == 3:
        return changes(a) or changes(c)
    if row["formula"] == 3:
        return changes(a) or changes(b) or changes(c, ".2f")
    if row["formula"] == 4:
        return changes(a * b)

    return changes(a * b) or changes(c) or changes(c**2)


#: JAFF is wrong for these rows: issue -> (why, the rows it affects).
OPEN_ISSUES = {
    "K3": ("formulas 0, 10, 11 (grains, XH) are 0", lambda r: r["itype"] in (0, 10, 11)),
    "K4": ("alpha, beta, gamma are rounded to 3 significant figures", _rounded),
}


def _read_table() -> tuple[dict[str, float], list[float], dict[int, list[dict]]]:
    """The table's conditions, temperatures and rows grouped by KIDA ID."""
    with gzip.open(TABLE, "rt", encoding="utf-8") as f:
        lines = f.read().splitlines()
    conditions = dict(
        item.split("=")
        for line in lines
        if line.startswith("# zeta=")
        for item in line[2:].split()
    )
    reader = csv.DictReader(line for line in lines if not line.startswith("#"))
    temperatures = [float(n[2:]) for n in reader.fieldnames if n.startswith("k_")]
    groups: dict[int, list[dict]] = defaultdict(list)
    for raw in reader:
        row = {k: float(v) for k, v in raw.items()}
        for key in ("id", "itype", "formula"):
            row[key] = int(row[key])
        row["k"] = [row[f"k_{t:g}"] for t in temperatures]
        groups[row["id"]].append(row)

    return {k: float(v) for k, v in conditions.items()}, temperatures, groups


CONDITIONS, TEMPERATURES, GROUPS = _read_table()


def _covers(row: dict, t: float) -> bool:
    return row["tmin"] <= t <= row["tmax"]


def _nautilus_differs(group: list[dict], t: float) -> str | None:
    """Why Nautilus's rate of this KIDA ID at *t* is wrong, or None.

    Only two-body rows (itype 4-8) have temperature ranges in Nautilus.
    """
    if group[0]["itype"] not in range(4, 9):
        return None

    tmin = min(r["tmin"] for r in group)
    tmax = max(r["tmax"] for r in group)
    if t > NOT_RELEVANT and tmax == NOT_RELEVANT:
        return "Nautilus clamps at the 'not relevant' bound 9999 K; JAFF has no bound"
    if len(group) == 1 or any(_covers(r, t) for r in group):
        return None
    if tmin < t < tmax:
        return "between two ranges: Nautilus takes the nearest edge, JAFF interpolates"
    if min(abs(tmin - t), abs(t - tmax)) >= NOT_RELEVANT:
        return (
            "9999 K or more outside every range: Nautilus's distances start at 9999, "
            "so it picks no row and the rate is 0 (ode_solver.f90:1103-1104, "
            "1140-1147); JAFF clamps the nearest row"
        )
    nearest = group[0] if t < tmin else group[-1]
    if nearest["formula"] != group[-1]["formula"]:
        return (
            "outside every range: Nautilus evaluates the nearest row with the last "
            "row's formula (ode_solver.f90:1236-1256); JAFF clamps the nearest row"
        )

    return None


def _open_issue(group: list[dict]) -> str | None:
    for issue, (_, affects) in OPEN_ISSUES.items():
        if any(affects(r) for r in group):
            return issue

    return None


def _nautilus_rate(group: list[dict], i: int) -> float:
    """The ID's rate at temperature *i*: its rows outside their range are 0 (floored)."""
    return max(r["k"][i] for r in group)


def _agrees(jaff: float, nautilus: float, group: list[dict]) -> bool:
    if nautilus <= NAUTILUS_FLOOR:
        return jaff <= NAUTILUS_FLOOR * (1 + 1e-12)
    rel = IONPOL2_REL if any(r["formula"] == 5 for r in group) else 1e-12

    return jaff == pytest.approx(nautilus, rel=rel, abs=0)


@pytest.fixture(scope="module")
def network():
    return Network(str(NETWORK), funcfile=False)


@pytest.fixture(scope="module")
def jaff_rates(network):
    """KIDA ID -> JAFF's rate coefficient at each table temperature."""
    densities = {s.name: 0.0 for s in network.species}
    densities["H"] = (1 - 2 * CONDITIONS["y_H2"]) * CONDITIONS["n_H"]
    densities["H2"] = CONDITIONS["y_H2"] * CONDITIONS["n_H"]
    coefficients = [r.rate.coefficient for r in network.reactions]
    values = [
        network.analysis.evaluate(
            coefficients,
            {
                "tgas": t,
                "crate": CONDITIONS["zeta"],
                "chi": CONDITIONS["uv_flux"],
                "av": CONDITIONS["av"],
            },
            densities,
        )
        for t in TEMPERATURES
    ]
    ids = [_kida_id(r) for r in network.reactions]

    return {kida_id: [float(v[j]) for v in values] for j, kida_id in enumerate(ids)}


def _kida_id(reaction) -> int:
    """The KIDA ID of the file row a reaction was read from (its first row)."""
    return int(str(reaction.source).split()[-3])


def _comparison(jaff_rates) -> dict[str, list[tuple[int, float]]]:
    """Every compared (ID, temperature), by outcome: "agree", an issue or "differ"."""
    outcome: dict[str, list[tuple[int, float]]] = defaultdict(list)
    for kida_id, rates in jaff_rates.items():
        group = GROUPS[kida_id]
        issue = _open_issue(group)
        for i, t in enumerate(TEMPERATURES):
            if _nautilus_differs(group, t):
                continue
            if _agrees(rates[i], _nautilus_rate(group, i), group):
                outcome["agree"].append((kida_id, t))
            else:
                outcome[issue or "differ"].append((kida_id, t))

    return outcome


def test_rates_match_nautilus(jaff_rates):
    differ = _comparison(jaff_rates).get("differ", [])
    report = [
        f"ID {i} at {t:g} K: JAFF {jaff_rates[i][TEMPERATURES.index(t)]!r}, "
        f"Nautilus {_nautilus_rate(GROUPS[i], TEMPERATURES.index(t))!r}"
        for i, t in differ[:20]
    ]

    assert differ == [], f"{len(differ)} differ:\n" + "\n".join(report)


@pytest.mark.parametrize("issue", sorted(OPEN_ISSUES))
def test_open_issues_still_differ(jaff_rates, issue):
    """An open issue that no longer changes any rate is fixed: remove its entry."""
    assert _comparison(jaff_rates).get(issue), f"{issue} is fixed: remove it"


def test_every_kida_id_is_a_reaction_or_a_duplicate(network, jaff_rates):
    """IDs without a JAFF reaction are rows repeating an earlier ID's reaction and range.

    Nautilus counts both rows of such a pair (they have different IDs); JAFF
    keeps one, by ``duplicate_policy``.
    """
    rows = {}
    for line in NETWORK.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.lstrip().startswith(("!", "#")):
            fields = line.split()
            key = (
                tuple(sorted(line[:34].split())),
                tuple(sorted(line[34:91].split())),
                fields[-6],
                fields[-5],
            )
            rows.setdefault(key, []).append(int(fields[-3]))
    duplicates = {i for ids in rows.values() for i in ids[1:]}

    assert set(jaff_rates) <= set(GROUPS)
    assert set(GROUPS) - set(jaff_rates) == duplicates
    assert len(duplicates) == 21
