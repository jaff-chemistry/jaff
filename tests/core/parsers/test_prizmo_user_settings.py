# ABOUTME: PRIZMO's runtime settings in rates: user_cr -> crate (cosmic_ray type),
# ABOUTME: user_Av -> av, whole words only; d2g stays a free parameter; user_crflux is KROME's

import pytest

from jaff.core.parsers.network._formats.prizmo.reaction import PrizmoReaction


def _parse(rate, reaction="H -> H+ + E"):
    return PrizmoReaction().parse(f"{reaction} [] {rate}", 1, {}, "n.dat")


@pytest.mark.parametrize("name", ["user_cr", "USER_CR", "user_CR"])
def test_user_cr_is_the_cosmic_ray_rate(name):
    fields = _parse(f"0.46e+00 * {name}")

    assert fields["rate"] == "0.46e+00 * crate"
    assert fields["type"] == "cosmic_ray"


@pytest.mark.parametrize("name", ["user_Av", "user_av", "USER_AV"])
def test_user_av_is_the_visual_extinction(name):
    assert _parse(f"1e-10 * exp(-2 * {name})")["rate"] == "1e-10 * exp(-2 * av)"


@pytest.mark.parametrize("name", ["user_crx", "my_user_cr", "user_avg"])
def test_only_whole_words_are_replaced(name):
    assert _parse(f"1e-10 * {name}")["rate"] == f"1e-10 * {name}"


def test_user_crflux_is_not_a_prizmo_name():
    assert _parse("1e-10 * user_crflux")["rate"] == "1e-10 * user_crflux"


def test_d2g_stays_a_free_parameter(make_network):
    net = make_network(
        ["H + H -> H2 [] 2.121e-17 * d2g / 1d-2", "H2 -> H + H [] 1e-17"], funcfile=False
    )

    assert {s.name for s in net.reactions[0].rate.coefficient.free_symbols} == {"d2g"}
