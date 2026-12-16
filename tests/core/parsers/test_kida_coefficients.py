# ABOUTME: KIDA rate coefficients use alpha, beta, gamma exactly as written in the file
# ABOUTME: (4 significant figures), for every rate law

import math

import pytest

from jaff import Network

# Real kida.uva.2024 rows by KIDA ID: each has a number with 4 significant figures,
# or a product of two (ionpol), that 3 would round.
ROWS = {
    # ITYPE 1, puts H and H2 in the network (CRP rates use n(H2))
    8: "H2         CR                     H          H                                             1.000e-01  0.000e+00  0.000e+00 2.00e+00 0.00e+00 logn  1  -9999   9999  1     8 1  1",
    # ITYPE 2 (CRP): alpha 1242
    7446: "NH2CH2OH   CRP                    NH2CH2O    H                                             1.242e+03  0.000e+00  0.000e+00 2.00e+00 0.00e+00 logn  2  -9999   9999  1  7446 1  1",
    # ITYPE 3 (photo): gamma 1.763
    275: "C5H        Photon                 H          C5                                            1.300e-09  0.000e+00  1.763e+00 2.00e+00 0.00e+00 logn  3  -9999   9999  2   275 1  2",
    # Kooij: beta -0.339, gamma -0.108
    3469: "C          OH                     H          CO                                            1.150e-10 -3.390e-01 -1.080e-01 2.00e+00 0.00e+00 logn  4     10    500  3  3469 2  2",
    # ionpol1: alpha * beta = 0.43 * 1.37e-9
    621: "CH         C+                     H          C2+                                           4.300e-01  1.370e-09  3.330e+00 2.00e+00 0.00e+00 logn  4     10    800  4   621 2  2",
    # ionpol2: gamma 0.154, gamma**2 = 0.023716
    634: "SiH        C+                     H          SiC+                                          1.000e+00  1.890e-09  1.540e-01 2.00e+00 0.00e+00 logn  4     10    800  5   634 1  1",
}

T, ZETA, CHI, AV = 100.0, 3.0e-17, 1.7, 2.5
N_H = 2.0e4
X = math.sqrt(300 / T)

#: Nautilus 2.1.4's rates (ode_solver.f90), with n(H2) / n_H = 0.4.
EXPECTED = {
    7446: 1242.0 * ZETA * 2 * 0.4,
    275: 1.3e-9 * math.exp(-1.763 * AV) * CHI,
    3469: 1.15e-10 * (T / 300) ** -0.339 * math.exp(0.108 / T),
    621: 0.43 * 1.37e-9 * (0.62 + 0.4767 * 3.33 * X),
    634: 1.0 * 1.89e-9 * (1 + 0.0967 * 0.154 * X + 0.154**2 * 300 / (10.526 * T)),
}


@pytest.fixture(scope="module")
def coefficients(tmp_path_factory):
    path = tmp_path_factory.mktemp("kida") / "coefficients.dat"
    path.write_text("\n".join(ROWS.values()) + "\n", encoding="utf-8")
    net = Network(str(path), funcfile=False)
    densities = {s.name: 0.0 for s in net.species}
    densities.update({"H": 0.2 * N_H, "H2": 0.4 * N_H})
    parameters = {"tgas": T, "crate": ZETA, "chi": CHI, "av": AV}

    return {
        int(str(r.source).split()[-3]): net.analysis.evaluate(
            r.rate.coefficient, parameters, densities
        )
        for r in net.reactions
    }


@pytest.mark.parametrize("kida_id", sorted(EXPECTED))
def test_coefficients_are_not_rounded(coefficients, kida_id):
    assert coefficients[kida_id] == pytest.approx(EXPECTED[kida_id], rel=1e-12, abs=0)
