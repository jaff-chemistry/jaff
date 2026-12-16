# ABOUTME: Global heating/cooling-rate plugins: [network.thermodynamics] heating_cooling_rate,
# ABOUTME: prescriptions in thermodynamics.heating_cooling with heatingCoolingRate; names unique

import pytest
from pydantic import ValidationError
from sympy import Float

from tests.helpers.heating_cooling_rate_plugins import install
from jaff import Network
from jaff.core.prescription import JfuncPrescription, PluginPrescription
from jaff.errors import ParserError
from jaff.physics.thermodynamics.config import ThermodynamicsConfig

LINES = "@format:idx, R, R, P, rate\n1, H, D, He, n_H\n"


@pytest.fixture(autouse=True)
def test_plugins(monkeypatch):
    """Only the test plugins are registered, for each test."""
    install(monkeypatch)


def _network(tmp_path, entries=None, jfunc=None):
    path = tmp_path / "net.dat"
    path.write_text(LINES, encoding="utf-8")
    if jfunc is not None:
        (tmp_path / "net.jfunc").write_text(jfunc, encoding="utf-8")
    thermodynamics = {"heating_cooling_rate": entries} if entries is not None else {}

    return Network(str(path), thermodynamics=thermodynamics)


def _extra(net):
    return net.thermodynamics.dEdt_extra.volumetric


def test_without_plugins_or_jfunc_the_extra_rate_is_zero(tmp_path):
    assert float(_extra(_network(tmp_path))) == pytest.approx(0.0)


def test_a_configured_plugin_sets_the_extra_rate(tmp_path):
    net = _network(tmp_path, [{"type": "constant_rate_test", "value": 2e-25}])

    assert float(_extra(net)) == pytest.approx(2e-25)


def test_plugins_are_summed(tmp_path):
    net = _network(
        tmp_path,
        [{"type": "constant_rate_test", "value": 2e-25}, {"type": "cooling_test"}],
    )
    tgas = net.symbols.tgas

    assert float(_extra(net).subs(tgas, 100.0)) == pytest.approx(2e-25 - 1e-28)


def test_the_jfunc_rate_is_added_to_the_plugins(tmp_path):
    net = _network(
        tmp_path,
        [{"type": "constant_rate_test", "value": 2e-25}],
        jfunc="@function heatingCoolingRate()\n    @return 3e-25\n",
    )

    assert float(_extra(net)) == pytest.approx(5e-25)


def test_same_type_with_other_settings_and_names_counts_each(tmp_path):
    net = _network(
        tmp_path,
        [
            {"type": "constant_rate_test", "value": 2e-25},
            {"type": "constant_rate_test", "name": "second", "value": 1e-25},
        ],
    )

    assert float(_extra(net)) == pytest.approx(3e-25)


def test_same_type_twice_without_names_is_rejected():
    entries = [
        {"type": "constant_rate_test", "value": 2e-25},
        {"type": "constant_rate_test", "value": 1e-25},
    ]

    with pytest.raises(ValidationError, match=r"heating_cooling_rate\.1.*name"):
        ThermodynamicsConfig.model_validate({"heating_cooling_rate": entries})


def test_names_are_unique_case_insensitively():
    entries = [
        {"type": "constant_rate_test", "name": "pe", "value": 2e-25},
        {"type": "cooling_test", "name": "PE"},
    ]

    with pytest.raises(ValidationError, match=r"heating_cooling_rate\.1.*'PE'"):
        ThermodynamicsConfig.model_validate({"heating_cooling_rate": entries})


def test_an_exact_copy_is_rejected():
    entry = {"type": "constant_rate_test", "value": 2e-25}

    with pytest.raises(ValidationError, match="heating_cooling_rate.1"):
        ThermodynamicsConfig.model_validate(
            {"heating_cooling_rate": [entry, dict(entry)]}
        )


def test_name_is_not_a_setting():
    entry = {"type": "constant_rate_test", "name": "pe", "value": 2e-25}
    config = ThermodynamicsConfig.model_validate({"heating_cooling_rate": [entry]})
    table = config.heating_cooling_rate[0]

    assert table.name == "pe"
    assert table.params.model_dump() == {"value": 2e-25}


def test_the_rate_enters_the_total_and_temperature_rates(tmp_path):
    net = _network(tmp_path, [{"type": "constant_rate_test", "value": 2e-25}])

    assert net.thermodynamics.dEdt_tot().volumetric.has(Float(2e-25))
    assert net.thermodynamics.dTdt_tot().has(Float(2e-25))


def test_unknown_type_is_rejected(tmp_path):
    with pytest.raises((ParserError, ValidationError), match="missing_model"):
        _network(tmp_path, [{"type": "missing_model"}])


def test_a_missing_required_setting_is_rejected(tmp_path):
    with pytest.raises((ParserError, ValidationError), match="value"):
        _network(tmp_path, [{"type": "constant_rate_test"}])


def test_type_is_required():
    with pytest.raises(ValidationError, match="type is required"):
        ThermodynamicsConfig.model_validate({"heating_cooling_rate": [{"value": 1.0}]})


def test_dumps_as_flat_tables():
    entries = [
        {"type": "constant_rate_test", "value": 2e-25},
        {"type": "cooling_test", "name": "lines"},
    ]
    config = ThermodynamicsConfig.model_validate({"heating_cooling_rate": entries})

    assert config.model_dump()["heating_cooling_rate"] == entries


class TestPrescriptions:
    """thermodynamics.heating_cooling: the prescriptions dEdt_extra is the total of."""

    JFUNC = "@function heatingCoolingRate()\n    @return 3e-25\n"

    def test_holds_the_jfunc_rate_then_the_entries_in_order(self, tmp_path):
        net = _network(
            tmp_path,
            [{"type": "constant_rate_test", "value": 2e-25}, {"type": "cooling_test"}],
            jfunc=self.JFUNC,
        )
        heating = net.thermodynamics.heating_cooling

        assert heating.names() == [
            "heatingcoolingrate",
            "constant_rate_test",
            "cooling_test",
        ]
        assert [p.source for p in heating] == ["jfunc", "plugin", "plugin"]
        assert {p.kind for p in heating} == {"heating_cooling_rate"}

    def test_an_entry_is_a_plugin_prescription(self, tmp_path):
        entry = {"type": "constant_rate_test", "name": "Background", "value": 2e-25}
        net = _network(tmp_path, [entry])
        prescription = net.thermodynamics.heating_cooling["background"]

        assert isinstance(prescription, PluginPrescription)
        assert prescription.name == "Background"
        assert prescription.parameters == ()
        assert prescription.settings.value == pytest.approx(2e-25)
        assert float(prescription.value()) == pytest.approx(2e-25)

    def test_the_jfunc_rate_is_a_jfunc_prescription(self, tmp_path):
        net = _network(tmp_path, jfunc=self.JFUNC)

        assert isinstance(
            net.thermodynamics.heating_cooling["heatingCoolingRate"], JfuncPrescription
        )

    def test_extra_rate_is_their_total(self, tmp_path):
        net = _network(
            tmp_path, [{"type": "constant_rate_test", "value": 2e-25}], jfunc=self.JFUNC
        )

        assert _extra(net) == net.thermodynamics.heating_cooling.total()

    def test_the_network_index_finds_them(self, tmp_path):
        net = _network(
            tmp_path, [{"type": "constant_rate_test", "value": 2e-25}], jfunc=self.JFUNC
        )
        heating = net.thermodynamics.heating_cooling

        assert net.prescriptions["constant_rate_test"] is heating["constant_rate_test"]
        assert net.prescriptions["heatingcoolingrate"] is heating["heatingcoolingrate"]
        assert "constant_rate_test" in net.prescriptions.names()

    def test_jfunc_helpers_stay_in_the_library(self, tmp_path):
        jfunc = "@function helper(x)\n    @return 2*x\n" + self.JFUNC
        net = _network(tmp_path, jfunc=jfunc)

        assert "helper" in net.prescriptions
        assert "helper" not in net.thermodynamics.heating_cooling

    def test_without_any_it_is_empty(self, tmp_path):
        assert len(_network(tmp_path).thermodynamics.heating_cooling) == 0

    def test_an_entry_named_like_a_jfunc_function_is_rejected(self, tmp_path):
        jfunc = "@function helper(x)\n    @return 2*x\n"

        with pytest.raises(ParserError, match="'HELPER'.*already"):
            _network(
                tmp_path,
                [{"type": "constant_rate_test", "name": "HELPER", "value": 2e-25}],
                jfunc=jfunc,
            )
