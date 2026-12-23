# ABOUTME: PRIZMO reaction type from the rate: whole words only (av, photo, crate, ntot),
# ABOUTME: so names that merely contain them (avgval, photon_flux) stay "unknown"

import pytest

from jaff.core.parsers.network._formats.prizmo.reaction import PrizmoReaction


def _type(rate, reaction="H + H -> H2"):
    return PrizmoReaction().parse(f"{reaction} [] {rate}", 1, {}, "n.dat")["type"]


@pytest.mark.parametrize(
    ("rate", "expected"),
    [
        ("1e-10 * exp(-2 * av)", "photo"),
        ("1e-10 * exp(-2 * Av)", "photo"),
        ("1e-10 * photo", "photo"),
        ("0.46 * user_cr", "cosmic_ray"),
        ("1e-10 * crate", "cosmic_ray"),
        ("1e-30 * ntot", "3_body"),
    ],
)
def test_whole_words_set_the_type(rate, expected):
    assert _type(rate) == expected


@pytest.mark.parametrize(
    "rate",
    [
        "1e-10 * exp(-avgval)",
        "1e-10 * wave",
        "1e-10 * photon_flux",
        "1e-10 * ntotal",
        "1e-10 * crate_scale",
    ],
)
def test_names_containing_them_do_not(rate):
    assert _type(rate) == "unknown"


def test_photo_keyword_still_makes_a_photo_reaction():
    assert _type("PHOTO, 13.6", reaction="H -> H+ + E") == "photo"
