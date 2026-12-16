# ABOUTME: References to another reaction's rate coefficient by name (reactions.reference):
# ABOUTME: placeholders rc[<s>] that Reactions.link resolves like rc_<N>, in any order

import pytest
from sympy import Float, Symbol

from jaff import Network
from jaff.errors import ParserError
from tests.helpers import energy_change_plugins, heating_cooling_rate_plugins
from tests.helpers import rate_coefficient_plugins

LINES = (
    "@format:idx, R, R, P, tmin, tmax, rate\n"
    "1, H, D, HD, NONE, NONE, 4e-12\n"  # 0: refers to reaction 2 (a plugin may)
    "2, H, H, H2, NONE, NONE, 1e-12\n"  # 1
    "3, H, C, CH, NONE, NONE, 3*rc_1\n"  # 2: its own rate holds an rc_<N>
)


@pytest.fixture(autouse=True)
def test_plugins(monkeypatch):
    """Only the test plugins are registered, for each test."""
    rate_coefficient_plugins.install(monkeypatch)
    energy_change_plugins.install(monkeypatch)
    heating_cooling_rate_plugins.install(monkeypatch)


def _network(tmp_path, reactions=None, **kwargs):
    path = tmp_path / "net.dat"
    path.write_text(LINES, encoding="utf-8")

    return Network(str(path), funcfile=False, reactions=reactions or {}, **kwargs)


def _rate(table):
    return {"rate_coefficient": table}


def test_reference_is_a_named_placeholder(tmp_path):
    net = _network(tmp_path)

    assert net.reactions.reference("H.H__H2") == Symbol("rc[H.H__H2]")
    assert net.reactions.reference("H.H__H2", type="grain") == Symbol("rc[H.H__H2|grain]")


def test_reference_resolves_to_the_final_rate_coefficient(tmp_path):
    net = _network(tmp_path)
    resolved = net.reactions.resolve_rate_references(net.reactions.reference("C.H__CH"))

    assert float(resolved) == pytest.approx(3e-12)


def test_rate_plugin_referencing_a_later_reaction(tmp_path):
    table = _rate({"type": "reference_test", "target": "C.H__CH"})
    net = _network(tmp_path, {"reaction": {"D.H__HD": table}})

    assert float(net.reactions["D.H__HD"].rate.coefficient) == pytest.approx(6e-12)


def test_rate_plugin_referencing_an_earlier_reaction(tmp_path):
    table = _rate({"type": "reference_test", "target": "D.H__HD"})
    net = _network(tmp_path, {"reaction": {"C.H__CH": table}})

    assert float(net.reactions["C.H__CH"].rate.coefficient) == pytest.approx(8e-12)


def test_reference_to_a_reaction_whose_rate_is_a_plugin(tmp_path):
    reactions = {
        "reaction": {
            "D.H__HD": _rate({"type": "reference_test", "target": "C.H__CH"}),
            "C.H__CH": _rate({"type": "scaled_test", "factor": 1e-13}),
        }
    }
    net = _network(tmp_path, reactions)

    assert net.reactions["D.H__HD"].rate.coefficient == 2 * Float(1e-13) * Symbol("tgas")


def test_energy_change_plugin_reference_is_linked(tmp_path):
    table = {
        "thermodynamics": {
            "energy_change": {"type": "reference_test", "target": "C.H__CH"}
        }
    }
    net = _network(tmp_path, {"reaction": {"D.H__HD": table}})

    assert float(net.reactions["D.H__HD"].energy.per_event) == pytest.approx(3e-24)


def test_heating_cooling_rate_plugin_reference_is_resolved(tmp_path):
    entry = {"type": "reference_test", "target": "H.H__H2"}
    net = _network(tmp_path, thermodynamics={"heating_cooling_rate": [entry]})
    dEdt = net.thermodynamics.dEdt_extra.volumetric

    assert not any(str(s).startswith("rc[") for s in dEdt.free_symbols)
    assert float(dEdt) == pytest.approx(1e-32)


def test_reference_to_a_missing_reaction_is_rejected(tmp_path):
    table = _rate({"type": "reference_test", "target": "H2._PHOTON__H.H"})

    with pytest.raises(ParserError, match=r"rc\[H2\._PHOTON__H\.H\].*not in the network"):
        _network(tmp_path, {"reaction": {"D.H__HD": table}})


def test_cycle_mixing_both_forms_is_rejected(tmp_path):
    # H.H__H2 (reaction 1) = 2 k(C.H__CH); C.H__CH = 3 rc_1: a cycle
    table = _rate({"type": "reference_test", "target": "C.H__CH"})

    with pytest.raises(ParserError, match="cycle") as err:
        _network(tmp_path, {"reaction": {"H.H__H2": table}})

    assert "rc[C.H__CH]" in err.value.message
    assert "rc_1" in err.value.message


@pytest.fixture(scope="module")
def cothin():
    return Network("COthin")  # C.C__C2 is both "unknown" and "3_body"


def test_type_picks_one_of_several_reactions(cothin):
    reactions = cothin.reactions
    resolved = reactions.resolve_rate_references(
        reactions.reference("C.C__C2", type="3_body")
    )

    assert resolved == reactions["C.C__C2", "3_body"].rate.coefficient


def test_ambiguous_reference_is_rejected(cothin):
    reactions = cothin.reactions

    with pytest.raises(ParserError, match="3_body.*unknown.*type="):
        reactions.resolve_rate_references(reactions.reference("C.C__C2"))


def test_reference_with_an_absent_type_is_rejected(cothin):
    reactions = cothin.reactions

    with pytest.raises(ParserError, match="photo"):
        reactions.resolve_rate_references(reactions.reference("C.C__C2", type="photo"))


def test_rc_n_still_works(tmp_path):
    net = _network(tmp_path)

    assert float(net.reactions["C.H__CH"].rate.coefficient) == pytest.approx(3e-12)
    assert net.reactions.resolve_rate_references(Symbol("rc_0")) == Float(4e-12)
