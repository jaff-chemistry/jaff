# ABOUTME: Plugin helpers as prescriptions: @register on (net, *parameters) functions, held
# ABOUTME: in every network's library; value()/call() from the signature

import pytest
import sympy as sp

from jaff.core.prescription import HelperPrescription, register
from jaff.errors import ParserError, RegistrationError
from tests.helpers.prescription_helpers import install


@pytest.fixture(autouse=True)
def test_helpers(monkeypatch):
    """Only the test helpers are registered, for each test."""
    return install(monkeypatch)


@pytest.fixture
def net(make_network):
    return make_network(["H + E -> H-  []  1e-10"], funcfile=False)


def test_helpers_are_in_the_library(net):
    helper = net.prescriptions["scaled_tgas"]

    assert isinstance(helper, HelperPrescription)
    assert helper.source == "plugin"
    assert helper.kind is None
    assert helper.name == "scaled_tgas"
    assert helper.parameters == (sp.Symbol("factor"),)


def test_call_substitutes_arguments(net):
    helper = net.prescriptions["scaled_tgas"]

    assert helper.call([sp.Integer(3)]) == 3 * net.symbols.tgas


def test_value_reads_parameters_as_network_quantities(net):
    helper = net.prescriptions["electron_density"]
    n_e = net.symbols.standardize(sp.Symbol("n_e"))

    assert helper.value() == 2 * n_e
    assert helper.call([sp.Symbol("x")]) == 2 * sp.Symbol("x")


def test_without_parameters(net):
    helper = net.prescriptions["no_parameters"]

    assert helper.parameters == ()
    assert helper.value() == 3 * net.symbols.tgas


def test_names_are_case_insensitive(net):
    assert net.prescriptions["SCALED_TGAS"] is net.prescriptions["scaled_tgas"]


def test_a_jfunc_function_of_the_same_name_is_rejected(make_network, tmp_path):
    (tmp_path / "f.jfunc").write_text("@function scaled_tgas(x)\n@return x\n")

    with pytest.raises(ParserError, match="'scaled_tgas'.*already"):
        make_network(["H + E -> H-  []  1e-10"], name="f.jet")


def test_registering_a_name_twice_raises():
    def scaled_tgas(net):
        return net

    with pytest.raises(RegistrationError, match="scaled_tgas"):
        register(scaled_tgas)


def test_first_parameter_must_be_net():
    def no_net(x):
        return x

    with pytest.raises(RegistrationError, match="net"):
        register(no_net)


@pytest.mark.parametrize(
    "signature",
    [
        "def f(net, *args): return 0",
        "def f(net, x=1): return 0",
        "def f(net, *, x): return 0",
    ],
)
def test_only_plain_positional_parameters(signature):
    scope = {}
    exec(signature, scope)

    with pytest.raises(RegistrationError, match="positional"):
        register(scope["f"])


def test_register_returns_the_function():
    def fresh(net):
        return net

    assert register(fresh) is fresh
