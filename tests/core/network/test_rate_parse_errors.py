# ABOUTME: A rate expression that does not parse is a ParserError naming the file, the
# ABOUTME: line and the rate, for every format (not a bare SyntaxError / TokenError)

import pytest

from jaff.errors import ParserError

BROKEN_RATES = ["1e-10 * (Tgas", "1e-10 ** * 2", "foo(Tgas) +", "1e-10 * Tgas)"]


@pytest.mark.parametrize("rate", BROKEN_RATES)
def test_prizmo_rate_that_does_not_parse(make_network, rate):
    lines = ["H2 -> H + H [] 1e-17", f"H + H -> H2 [] {rate}"]

    with pytest.raises(ParserError) as info:
        make_network(lines, name="broken.jet", funcfile=False)

    message = str(info.value)
    assert "broken.jet" in message
    assert "Line number: 2" in message
    assert "Invalid rate expression" in message
    assert rate.lower() in message


def test_krome_rate_that_does_not_parse(make_network):
    lines = ["@format:idx,R,R,P,rate", "1,H,H,H2,1e-10*(Tgas"]

    with pytest.raises(ParserError) as info:
        make_network(lines, name="broken.krome", funcfile=False)

    message = str(info.value)
    assert "Line number: 2" in message
    assert "1,H,H,H2,1e-10*(Tgas" in message
