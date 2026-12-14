# ABOUTME: The plugin helpers in plugins/reactions/_utils are registered prescriptions, each
# ABOUTME: equal to the GOW .jfunc function it was ported from (value() and call())

import pytest
import sympy as sp

from jaff import Network

#: Helper -> the GOW .jfunc function it replaces.
PORTED = {
    "glassgold_langer_1974_secondary_factor": "kcr_H_fac",
    "dalgarno_mccray_1972_heat_h": "qcr_H",
    "glassgold_2012_krumholz_2014_heat_h2": "qcr_H2",
    "visser2018_critical_density": "ncrH2",
}


@pytest.fixture(scope="module")
def gow():
    return Network("GOW")


@pytest.mark.parametrize("helper", PORTED)
def test_is_a_plugin_prescription_of_every_network(gow, helper):
    prescription = gow.prescriptions[helper]

    assert prescription.source == "plugin"
    assert prescription.name == helper


@pytest.mark.parametrize(("helper", "jfunc"), PORTED.items())
def test_value_is_the_ported_jfunc_function(gow, helper, jfunc):
    assert gow.prescriptions[helper].value() == gow.prescriptions[jfunc].value()


def test_call_substitutes_the_photodissociation_rate(gow):
    k = sp.Symbol("k")
    ported = gow.prescriptions["visser2018_critical_density"]
    jfunc = gow.prescriptions["ncrH2"]
    tgas, n_hnuc = gow.symbols.tgas, gow.symbols.n_hnuc
    h, h2 = (gow.symbols.ndens[gow.species[s].index] for s in ("H", "H2"))

    assert ported.parameters == (sp.Symbol("k_photo"),)
    assert ported.call([k]) == jfunc.call([tgas, n_hnuc, h, h2, k])
