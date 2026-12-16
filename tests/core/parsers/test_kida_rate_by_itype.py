# ABOUTME: KIDA rate laws of ITYPE 1-3 come from the ITYPE column, as in Nautilus
# ABOUTME: (ode_solver.f90), even where the row's formula column disagrees

import math

import pytest

from jaff import Network

# Real kida.uva.2024 rows by KIDA ID (file line in the comment).  Every coefficient has at
# most three significant figures, so these tests do not depend on how they are
# rounded.
ROWS = {
    # line 2: ITYPE 1, formula 1: N2 + _CR -> N + N
    1: "N2         CR                     N          N                                             5.000e+00  0.000e+00  0.000e+00 1.25e+00 0.00e+00 logn  1  -9999   9999  1     1 1  1",
    # line 9: ITYPE 1, formula 1; also puts H and H2 in the network (CRP rates use n(H2)): H2 + _CR -> H + H
    8: "H2         CR                     H          H                                             1.000e-01  0.000e+00  0.000e+00 2.00e+00 0.00e+00 logn  1  -9999   9999  1     8 1  1",
    # line 13: ITYPE 2, formula 1: HC7N + _CRP -> CN + C6H
    12: "HC7N       CRP                    CN         C6H                                           1.750e+03  0.000e+00  0.000e+00 1.50e+00 0.00e+00 logn  2  -9999   9999  1    12 1  1",
    # line 248: ITYPE 2, but formula 2 (photo): CH3NCO + _CRP -> OCN + CH3
    247: "CH3NCO     CRP                    OCN        CH3                                           4.000e+03  0.000e+00  0.000e+00 0.00e+00 0.00e+00 logn  2  -9999   9999  2   247 1  1",
    # line 270: ITYPE 3, formula 2: C4H2 + _PHOTON -> H + C4H
    269: "C4H2       Photon                 H          C4H                                           1.900e-09  0.000e+00  1.640e+00 2.00e+00 0.00e+00 logn  3  -9999   9999  2   269 1  2",
    # line 8204: ITYPE 3, but formula 1 (cosmic ray): HCCS + _PHOTON -> CS + CH
    7593: "HCCS       Photon                 CS         CH                                            1.900e-09  0.000e+00  1.700e+00 2.00e+00 0.00e+00 logn  3  -9999   9999  1  7593 1  1",
    # line 8198: a Photon reactant, but ITYPE 2 and formula 1: HCCP + _PHOTON -> H + CCP
    7587: "HCCP       Photon                 H          CCP                                           1.900e-09  0.000e+00  1.700e+00 2.00e+00 0.00e+00 logn  2  -9999   9999  1  7587 1  1",
}

ZETA, CHI, AV = 3.0e-17, 1.7, 2.5
N_H = 2.0e4
#: n(H2) / n_H nuclei = 0.4: Nautilus's Y(H2) / 0.5 is then 0.8.
H2_FACTOR = 2.0 * 0.4


def _nautilus(itype: int, a: float, c: float) -> float:
    """Nautilus 2.1.4's rate of an ITYPE 1-3 row (ode_solver.f90:1090, 1518, 1540)."""
    if itype == 1:
        return a * ZETA
    if itype == 2:
        return a * ZETA * H2_FACTOR

    return a * math.exp(-c * AV) * CHI


@pytest.fixture(scope="module")
def coefficients(tmp_path_factory):
    path = tmp_path_factory.mktemp("kida") / "itype.dat"
    path.write_text("\n".join(ROWS.values()) + "\n", encoding="utf-8")
    net = Network(str(path), funcfile=False)
    densities = {s.name: 0.0 for s in net.species}
    densities.update({"H": 0.2 * N_H, "H2": 0.4 * N_H})
    parameters = {"tgas": 50.0, "crate": ZETA, "chi": CHI, "av": AV}

    return {
        int(str(r.source).split()[-3]): net.analysis.evaluate(
            r.rate.coefficient, parameters, densities
        )
        for r in net.reactions
    }


@pytest.mark.parametrize(
    ("kida_id", "itype", "a", "c"),
    [
        (1, 1, 5.0, 0.0),
        (8, 1, 0.1, 0.0),
        (12, 2, 1.75e3, 0.0),
        (247, 2, 4.0e3, 0.0),
        (269, 3, 1.9e-9, 1.64),
        (7593, 3, 1.9e-9, 1.7),
        (7587, 2, 1.9e-9, 1.7),
    ],
)
def test_rate_follows_itype(coefficients, kida_id, itype, a, c):
    assert coefficients[kida_id] == pytest.approx(
        _nautilus(itype, a, c), rel=1e-12, abs=0
    )


def test_other_formulas_keep_their_meaning(tmp_path):
    """Only formulas 1 and 2 defer to ITYPE: formula 7 (rate from the .jfunc, as in
    networks/GOW) stays a 0.0 placeholder whatever the ITYPE and alpha."""
    line = "H          CR                     H+         e-                                            5.000e-01  0.000e+00  0.000e+00 2.00e+00 0.00e+00 logn  1  -9999   9999  7     1 1  1"
    path = tmp_path / "custom.dat"
    path.write_text(line + "\n", encoding="utf-8")

    (reaction,) = Network(str(path), funcfile=False).reactions

    assert float(reaction.rate.coefficient) == pytest.approx(0.0, abs=0)
