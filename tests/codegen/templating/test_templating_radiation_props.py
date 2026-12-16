# ABOUTME: Tests for the radiation template properties: each band's spectral index
# ABOUTME: through REPEAT radiation_spectral_indices and GET radiation_spectral_index

import pytest

from jaff import Network
from jaff.codegen.templating import TemplateParser
from jaff.errors import ParserError
from tests._paths import FIXTURES_DIR

NETWORK = FIXTURES_DIR / "react_cie_hepp.jet"


@pytest.fixture(scope="module")
def plain() -> Network:
    return Network(str(NETWORK))


@pytest.fixture(scope="module")
def banded() -> Network:
    radiation = {"bands": [6.0, 13.6, 100.0, "inf"], "profile_index": [0, 1.5, 0]}
    return Network(str(NETWORK), radiation=radiation)


def render(net, tmp_path, text) -> str:
    template = tmp_path / "t.py"
    template.write_text(text, encoding="utf-8")
    return TemplateParser(net, template, echo_directives=False).parse_file()


REPEAT = (
    "$$JAFF REPEAT idx, radiation_spectral_index IN radiation_spectral_indices\n"
    "alpha[$idx$] = $radiation_spectral_index$\n"
    "$$JAFF END\n"
)


def test_repeat_gives_one_spectral_index_per_band(banded, tmp_path):
    lines = render(banded, tmp_path, REPEAT).splitlines()
    assert [line.split(" = ")[0] for line in lines] == [
        "alpha[0]",
        "alpha[1]",
        "alpha[2]",
    ]
    assert [float(line.split(" = ")[1]) for line in lines] == pytest.approx(
        [0.0, 1.5, 0.0]
    )


def test_repeat_spreads_a_scalar_spectral_index_over_every_band(tmp_path):
    radiation = {"bands": [6.0, 13.6, 100.0], "profile_index": 2}
    net = Network(str(NETWORK), radiation=radiation)
    values = [line.split(" = ")[1] for line in render(net, tmp_path, REPEAT).splitlines()]
    assert [float(v) for v in values] == pytest.approx([2.0, 2.0])


def test_repeat_without_radiation_gives_nothing(plain, tmp_path):
    assert render(plain, tmp_path, REPEAT) == ""


def test_repeat_horizontal_lists_the_spectral_indices(banded, tmp_path):
    text = (
        "$$JAFF REPEAT radiation_spectral_index IN radiation_spectral_indices\n"
        "alpha = [$radiation_spectral_index$, ]\n"
        "$$JAFF END\n"
    )
    out = render(banded, tmp_path, text).strip()
    assert out.startswith("alpha = [")
    values = out.removeprefix("alpha = [").removesuffix("]").split(", ")
    assert [float(v) for v in values] == pytest.approx([0.0, 1.5, 0.0])


@pytest.mark.parametrize("band, expected", [("0", 0.0), ("1", 1.5), ("2", 0.0)])
def test_get_gives_one_band_spectral_index(banded, tmp_path, band, expected):
    text = (
        f"$$JAFF GET radiation_spectral_index IN {band}\n"
        "a = $radiation_spectral_index$\n"
        "$$JAFF END\n"
    )
    out = render(banded, tmp_path, text).strip()
    assert float(out.removeprefix("a = ")) == pytest.approx(expected)


@pytest.mark.parametrize("band", ["3", "-1", "H", "1.0"])
def test_get_rejects_a_band_the_network_does_not_have(banded, tmp_path, band):
    text = f"$$JAFF GET radiation_spectral_index IN {band}\na\n$$JAFF END\n"
    with pytest.raises(ParserError, match="needs a radiation band number"):
        render(banded, tmp_path, text)


def test_get_without_radiation_is_an_error(plain, tmp_path):
    text = "$$JAFF GET radiation_spectral_index IN 0\na\n$$JAFF END\n"
    with pytest.raises(ParserError, match="needs a radiation band number"):
        render(plain, tmp_path, text)
