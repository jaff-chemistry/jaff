# ABOUTME: The configuration reference page generated from the config models: one
# ABOUTME: section per TOML table, keys with type/default/description, built in CI

import pytest

from jaff.config.reference import config_reference


@pytest.fixture(scope="module")
def page():
    return config_reference()


def _section(page, header):
    """The text of the section whose heading names *header*, up to the next one."""
    start = page.index(f"## `{header}`")
    end = page.find("\n## ", start + 1)

    return page[start : end if end != -1 else None]


def test_marked_as_generated(page):
    assert "python -m jaff.config.reference" in page


def test_one_section_per_table(page):
    for header in [
        "[jaffgen]",
        "[network]",
        "[network.reactions]",
        "[network.reactions.photo]",
        "[network.reactions.photo.shielding]",
        '[network.reactions.reaction."<serialized>"]',
        "[network.radiation]",
        "[network.dust]",
        "[network.dust.pe]",
        "[network.thermodynamics.eos]",
    ]:
        assert f"## `{header}`" in page, header


def test_key_row_has_type_default_and_description(page):
    radiation = _section(page, "[network.radiation]")

    assert '| `bands` | array of number or `"inf"` | required |' in radiation
    assert "band edges" in radiation


def test_choices_are_listed(page):
    reactions = _section(page, "[network.reactions]")

    assert '`"clip"` or `"extrapolate"`' in reactions
    assert "| `t_cutoff` |" in reactions


def test_default_values(page):
    network = _section(page, "[network]")

    assert "| `strict` | boolean | `false` |" in network
    assert "| `label` | string | unset |" in network


def test_per_reaction_table_points_to_the_global_one(page):
    per_reaction = _section(page, '[network.reactions.reaction."<serialized>"]')

    assert "Same keys as `[network.reactions]`" in per_reaction


def test_eos_types_have_their_own_keys(page):
    eos = _section(page, "[network.thermodynamics.eos]")

    assert '### `type = "multi_gamma"`' in eos
    assert "| `default_gamma` |" in eos


def test_shielding_plugins_have_their_own_keys(page):
    shielding = _section(page, "[network.reactions.photo.shielding]")

    assert '### `type = "hg2015"`' in shielding
    assert "only for `H2._PHOTON__H.H`" in shielding
    assert "| `shielded_by` |" in shielding


def test_table_cells_contain_no_raw_pipes(page):
    for line in page.splitlines():
        if line.startswith("| `"):
            cells = line.replace("\\|", "").split("|")
            assert len(cells) == 6, line


RATE = '[network.reactions.reaction."<serialized>".rate_coefficient]'
ENERGY = '[network.reactions.reaction."<serialized>".thermodynamics.energy_change]'


def _list_section(page, header):
    """The text of the array-of-tables section *header* (``[[...]]``)."""
    return _section(page, f"[{header}]")


@pytest.mark.parametrize(
    "header",
    [RATE, ENERGY, "[network.reactions.photo.shielding]"],
)
def test_plugin_tables_have_no_params_key(page, header):
    section = _section(page, header)

    assert "| `params` |" not in section
    assert ".params]" not in page


def test_plugin_tables_list_type_as_a_key(page):
    assert "| `type` | string | required |" in _section(page, ENERGY)
    assert '| `type` | string | `"leiden"` |' in _section(
        page, "[network.reactions.photo.shielding]"
    )


def test_rate_coefficient_does_not_copy_the_energy_change_table(page):
    assert "Same keys as" not in _section(page, RATE)


@pytest.mark.parametrize(
    ("header", "plugin", "reaction"),
    [
        (RATE, "glassgold_langer_1974", "H._CR__H+.e-"),
        (RATE, "glassgold_langer_1974", "H2._CR__H2+.e-"),
        (ENERGY, "dalgarno_mccray_1972", "H._CR__H+.e-"),
        (ENERGY, "glassgold_2012_krumholz_2014", "H2._CR__H2+.e-"),
        (ENERGY, "hollenbach_mckee_1979", "H.H._GRAIN__H2"),
    ],
)
def test_each_plugin_has_a_subsection_with_its_reaction(page, header, plugin, reaction):
    assert f'### `type = "{plugin}"` — only for `{reaction}`' in _section(page, header)


def test_a_plugin_subsection_lists_its_settings(page):
    section = _section(page, ENERGY)
    start = section.index('### `type = "dalgarno_mccray_1972"`')
    subsection = section[start : section.find("\n### ", start + 1)]

    assert "| `secondary_ionizations` |" in subsection
    assert '`"glassgold_langer_1974"` or `"none"`' in subsection


@pytest.mark.parametrize(
    ("parent", "key"),
    [
        ("[network.thermodynamics]", "heating_cooling_rate"),
        ("[network.radiation]", "emissivity"),
        ("[network.radiation]", "absorption_coefficient"),
    ],
)
def test_plugin_lists_have_an_array_of_tables_section(page, parent, key):
    header = f"[{parent[1:-1]}.{key}]"
    row = next(
        line for line in _section(page, parent).splitlines() if f"| `{key}` |" in line
    )
    section = _list_section(page, header)

    assert f"See `[{header}]`." in row
    assert "| `type` | string | required |" in section
    assert "| `name` | string | unset |" in section


def test_a_plugin_subsection_starts_with_the_plugin_summary(page):
    section = _section(page, RATE)
    start = section.index(
        '### `type = "glassgold_langer_1974"` — only for `H._CR__H+.e-`'
    )

    assert section[start:].split("\n\n")[1].startswith("H is ionized at the primary rate")
    assert "Base of the settings" not in section


def test_a_list_without_plugins_says_so(page):
    assert "No plugins of this kind are registered." in _list_section(
        page, "[network.thermodynamics.heating_cooling_rate]"
    )
