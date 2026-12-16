# ABOUTME: Prescription (value/call of a named piece of physics) and Prescriptions (the
# ABOUTME: catalogue: lookup by name, order, clash on add, total on demand)

import pytest
import sympy as sp

from jaff.core.prescription import Prescription, Prescriptions
from jaff.errors import ParserError

X, TGAS = sp.symbols("x tgas")


class Scaled(Prescription):
    """``factor * x * tgas`` with the parameter ``x``."""

    source = "test"

    def __init__(self, net, name, factor=1, kind=None):
        super().__init__(net, name, parameters=(X,), kind=kind)
        self.factor = factor
        self.bodies = 0

    def body(self):
        self.bodies += 1
        return self.factor * X * TGAS


@pytest.fixture
def net(make_network):
    return make_network(["H + E -> H-  []  1e-10"], funcfile=False)


class TestPrescription:
    def test_call_replaces_parameters_by_arguments(self, net):
        assert Scaled(net, "f", 3).call([sp.Integer(2)]) == 6 * TGAS

    def test_wrong_argument_count_raises(self, net):
        with pytest.raises(ParserError, match="argument"):
            Scaled(net, "f").call([])

    def test_value_reads_parameters_as_network_quantities(self, net):
        # x names no network quantity, so it stays a symbol
        assert Scaled(net, "f", 2).value() == 2 * X * TGAS

    def test_value_is_cached(self, net):
        prescription = Scaled(net, "f")

        assert prescription.value() is prescription.value()
        assert prescription.bodies == 1

    def test_expr_is_the_value(self, net):
        prescription = Scaled(net, "f", 2)

        assert prescription.expr is prescription.value()

    def test_attributes(self, net):
        prescription = Scaled(net, "F", kind="heating_cooling_rate")

        assert prescription.name == "F"
        assert prescription.source == "test"
        assert prescription.kind == "heating_cooling_rate"
        assert prescription.parameters == (X,)
        assert prescription.settings is None
        assert prescription.reference is None


class TestPrescriptions:
    def test_lookup_is_case_insensitive(self, net):
        f = Scaled(net, "Heating")
        catalogue = Prescriptions([f])

        assert catalogue["heating"] is f
        assert catalogue["HEATING"] is f
        assert "hEaTiNg" in catalogue

    def test_missing_name_raises_key_error(self, net):
        with pytest.raises(KeyError, match="cooling"):
            Prescriptions()["cooling"]

    def test_iterates_prescriptions_in_order(self, net):
        a, b = Scaled(net, "b"), Scaled(net, "a")
        catalogue = Prescriptions([a, b])

        assert list(catalogue) == [a, b]
        assert catalogue.names() == ["b", "a"]
        assert len(catalogue) == 2

    def test_adding_a_name_twice_raises(self, net):
        catalogue = Prescriptions([Scaled(net, "f")])

        with pytest.raises(ParserError, match="'F'.*already"):
            catalogue.add(Scaled(net, "F"))

    def test_total_sums_the_values(self, net):
        catalogue = Prescriptions([Scaled(net, "a", 2), Scaled(net, "b", 3)])

        assert catalogue.total() == 5 * X * TGAS

    def test_total_of_none_is_zero(self):
        total = Prescriptions().total()

        assert total == sp.Float(0.0)
        assert isinstance(total, sp.Float)

    def test_only_strings_are_contained(self, net):
        assert 1 not in Prescriptions([Scaled(net, "f")])
