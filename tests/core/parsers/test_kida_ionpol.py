# ABOUTME: A KIDA reaction split into an ionpol1 (cold) and an ionpol2 (warm) row is
# ABOUTME: one Su-Chesnavich curve: each row in its range, ionpol1 clamped below it

"""Mixed ionpol1 / ionpol2 reactions (Wakelam et al. 2012, eqs 2-4).

With ``x = gamma * sqrt(300 / T)``, ``k / (alpha * beta)`` is
``0.62 + 0.4767 x`` for ``x >= 2`` (ionpol1, cold) and
``1 + 0.0967 x + x**2 / 10.526`` for ``x < 2`` (ionpol2, warm).  KIDA splits
such a reaction at ``x = 2`` into two rows.  Below the lowest range JAFF clamps
the ionpol1 row (``t_cutoff = "clip"``), as Nautilus does for a single row
(ode_solver.f90:1166-1170); Nautilus's fallback for a split reaction evaluates
the ionpol2 formula there instead (ode_solver.f90:1236-1256), which is a bug.
"""

import math

import pytest

from jaff import Network

# kida.uva.2024 lines 624-625 (KIDA ID 623): HCl + C+ -> H + CCl+.
ROWS = (
    "HCl        C+                     H          CCl+                                          1.000e+00  1.240e-09  2.340e+00 2.00e+00 0.00e+00 logn  4     10    412  4   623 1  1",
    "HCl        C+                     H          CCl+                                          1.000e+00  1.240e-09  2.340e+00 2.00e+00 0.00e+00 logn  4    413    800  5   623 2  1",
)
ALPHA, BETA, GAMMA = 1.0, 1.24e-9, 2.34


def _ionpol1(t: float) -> float:
    return ALPHA * BETA * (0.62 + 0.4767 * GAMMA * math.sqrt(300 / t))


def _ionpol2(t: float) -> float:
    x = GAMMA * math.sqrt(300 / t)

    return ALPHA * BETA * (1 + 0.0967 * x + x**2 / 10.526)


@pytest.fixture(scope="module")
def rate(tmp_path_factory):
    path = tmp_path_factory.mktemp("kida") / "ionpol.dat"
    path.write_text("\n".join(ROWS) + "\n", encoding="utf-8")
    net = Network(str(path), funcfile=False)
    (reaction,) = net.reactions

    return lambda t: net.analysis.evaluate(reaction.rate.coefficient, {"tgas": t})


def test_the_two_pieces_meet_at_x_2():
    t_switch = 300 * GAMMA**2 / 4  # x = 2: 410.7 K, where KIDA splits the rows

    assert _ionpol1(t_switch) == pytest.approx(_ionpol2(t_switch), rel=1e-4, abs=0)


@pytest.mark.parametrize("t", [10.0, 100.0, 412.0])
def test_ionpol1_row_in_its_range(rate, t):
    assert rate(t) == pytest.approx(_ionpol1(t), rel=1e-12, abs=0)


@pytest.mark.parametrize("t", [1.0, 5.0])
def test_below_every_range_the_ionpol1_row_is_clamped(rate, t):
    assert rate(t) == pytest.approx(_ionpol1(10.0), rel=1e-12, abs=0)


@pytest.mark.xfail(reason="K4: gamma**2 is rounded to 3 significant figures", strict=True)
@pytest.mark.parametrize("t", [413.0, 600.0, 800.0])
def test_ionpol2_row_in_its_range(rate, t):
    assert rate(t) == pytest.approx(_ionpol2(t), rel=1e-12, abs=0)
