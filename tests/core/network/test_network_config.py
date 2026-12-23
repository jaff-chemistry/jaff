# ABOUTME: NetworkConfig: [network] keys and sections (reactions, radiation, dust, ...),
# ABOUTME: and load_network_config (defaults < jaff.toml < config < overrides)

from pathlib import Path

import pytest
from pydantic import ValidationError

from jaff import Network
from jaff.config import NETWORKS_DIR
from jaff.core.network.config import (
    JaffTomlConfig,
    NetworkConfig,
    jaff_toml_for,
    load_network_config,
)
from jaff.core.reaction.config import ReactionsConfig
from jaff.errors import ParserError
from jaff.physics.dust.config import DustConfig
from jaff.physics.thermodynamics.config import ThermodynamicsConfig


class TestNetworkConfig:
    def test_defaults(self):
        cfg = NetworkConfig()

        assert cfg.label is None
        assert cfg.strict is False
        assert cfg.funcfile is True
        assert cfg.expand_nuclei is True
        assert cfg.reactions == ReactionsConfig()
        assert cfg.radiation is None
        assert cfg.dust is None
        assert cfg.thermodynamics == ThermodynamicsConfig()

    def test_sections_are_validated(self):
        cfg = NetworkConfig.model_validate(
            {
                "reactions": {"t_cutoff": "extrapolate"},
                "radiation": {"bands": [6.0, 13.6]},
                "thermodynamics": {"eos": {"gamma": 1.4}},
            }
        )

        assert cfg.reactions.t_cutoff == "extrapolate"
        assert cfg.radiation is not None
        assert cfg.radiation.bands == [6.0, 13.6]
        assert cfg.thermodynamics.eos.type == "ideal"

    def test_empty_dust_table_enables_dust_with_defaults(self):
        assert NetworkConfig.model_validate({"dust": {}}).dust == DustConfig()

    @pytest.mark.parametrize("funcfile", [True, False])
    def test_funcfile_accepts_bool(self, funcfile):
        assert NetworkConfig(funcfile=funcfile).funcfile is funcfile

    @pytest.mark.parametrize("funcfile", ["net.jfunc", Path("net.jfunc")])
    def test_funcfile_path_becomes_path(self, funcfile):
        assert NetworkConfig.model_validate({"funcfile": funcfile}).funcfile == Path(
            "net.jfunc"
        )

    def test_rejects_string_for_bool(self):
        with pytest.raises(ValidationError, match="strict"):
            NetworkConfig.model_validate({"strict": "true"})

    @pytest.mark.parametrize(
        "key", ["errors", "config", "duplicate_policy", "rates", "eos"]
    )
    def test_rejects_old_and_moved_keys(self, key):
        with pytest.raises(ValidationError, match=key):
            NetworkConfig.model_validate({key: {}})


class TestJaffTomlFor:
    def test_next_to_network_file(self, tmp_path):
        net = tmp_path / "net.jet"
        net.write_text("")

        assert jaff_toml_for(net) == tmp_path / "jaff.toml"

    def test_predefined_network_name(self):
        assert jaff_toml_for(Path("GOW")) == NETWORKS_DIR / "GOW" / "jaff.toml"


@pytest.fixture
def network(tmp_path):
    """A network file in tmp_path/net; write(name, text) writes under tmp_path."""
    (tmp_path / "net").mkdir()
    net = tmp_path / "net" / "net.jet"
    net.write_text("")

    def write(name, text):
        path = tmp_path / name
        path.write_text(text)

        return path

    return net, write


class TestLoadNetworkConfig:
    def test_nothing_gives_defaults(self, network):
        net, _ = network

        assert load_network_config(net) == NetworkConfig()

    def test_jaff_toml_next_to_network_is_applied(self, network):
        net, write = network
        write("net/jaff.toml", '[network]\nlabel = "auto"\n')

        assert load_network_config(net).label == "auto"

    def test_config_merges_over_jaff_toml(self, network):
        net, write = network
        write("net/jaff.toml", '[network]\nlabel = "auto"\nstrict = true\n')

        cfg = load_network_config(net, {"label": "mine"})

        assert cfg.label == "mine"
        assert cfg.strict is True

    def test_config_file_layers_over_jaff_toml(self, network):
        net, write = network
        write("net/jaff.toml", '[network]\nlabel = "auto"\nstrict = true\n')
        write("extra.toml", '[network]\nlabel = "extra"\n')

        cfg = load_network_config(net, "extra.toml", cwd=net.parent.parent)

        assert cfg.label == "extra"
        assert cfg.strict is True

    def test_dict_layer_paths_resolve_against_cwd(self, network):
        net, _ = network

        cfg = load_network_config(net, {"funcfile": "aux.jfunc"}, cwd=net.parent)

        assert cfg.funcfile == (net.parent / "aux.jfunc").resolve()

    def test_model_layer_only_overrides_keys_it_sets(self, network):
        net, write = network
        write("net/jaff.toml", "[network]\nstrict = true\n")

        cfg = load_network_config(net, NetworkConfig(label="m"))

        assert cfg.label == "m"
        assert cfg.strict is True

    def test_overrides_beat_config(self, network):
        net, _ = network

        cfg = load_network_config(
            net, {"label": "a", "strict": True}, overrides={"strict": False}
        )

        assert cfg.label == "a"
        assert cfg.strict is False

    def test_overrides_merge_key_by_key(self, network):
        net, write = network
        write(
            "net/jaff.toml",
            '[network.reactions]\nt_cutoff = "extrapolate"\n'
            '[network.reactions.photo]\npi_database = "verner"\n',
        )

        cfg = load_network_config(
            net, overrides={"reactions": {"duplicate_policy": "error"}}
        )

        assert cfg.reactions.t_cutoff == "extrapolate"
        assert cfg.reactions.photo.pi_database == "verner"
        assert cfg.reactions.duplicate_policy == "error"

    @pytest.mark.parametrize(
        "config", [[{"label": "a"}], JaffTomlConfig(), ({"label": "a"},)]
    )
    def test_only_one_config_source(self, network, config):
        net, _ = network

        with pytest.raises(TypeError, match="config"):
            load_network_config(net, config)

    def test_model_layer_with_shielding_round_trips(self, network):
        net, _ = network
        model = NetworkConfig.model_validate(
            {
                "reactions": {
                    "photo": {"shielding": {"type": "leiden", "shielded_by": ["self"]}}
                }
            }
        )

        cfg = load_network_config(net, model)

        assert cfg.reactions.photo.shielding == model.reactions.photo.shielding

    def test_invalid_layer_is_parser_error(self, network):
        net, _ = network

        with pytest.raises(ParserError, match=r"network\.rates: unknown key"):
            load_network_config(net, {"rates": {}})


class TestNetworkUsesConfig:
    """Network builds net.config: defaults < jaff.toml < config < keyword arguments."""

    NET = "H + H -> H2 [10,1000] 1e-10\nH2 -> H + H [10,1000] 1e-10\n"

    def _net(self, make_network, **kwargs):
        return make_network(self.NET, name="n.dat", funcfile=False, **kwargs)

    def test_net_config_comes_from_jaff_toml(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text('[network]\nlabel = "from_toml"\n')

        net = self._net(make_network)

        assert isinstance(net.config, NetworkConfig)
        assert net.config.label == "from_toml"
        assert net.label == "from_toml"

    def test_keyword_beats_jaff_toml(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text('[network]\nlabel = "from_toml"\n')

        assert self._net(make_network, label="kw").label == "kw"

    def test_unset_keyword_keeps_jaff_toml(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text("[network]\nexpand_nuclei = false\n")

        net = self._net(make_network)

        assert net.config.expand_nuclei is False
        assert net.config.expand_nuclei is False

    def test_config_dict_merges_over_jaff_toml(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text('[network]\nlabel = "from_toml"\n')

        net = self._net(make_network, config={"expand_nuclei": False})

        assert net.label == "from_toml"
        assert net.config.expand_nuclei is False

    def test_config_dict_is_the_network_table(self, make_network):
        net = self._net(make_network, config={"label": "from_dict"})

        assert net.label == "from_dict"

    def test_strict_keyword(self, make_network):
        assert self._net(make_network, strict=True).config.strict is True

    def test_old_jaff_toml_key_is_reported(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text('[network.rates]\nT_cutoff = "clip"\n')

        with pytest.raises(ParserError, match=r"network\.rates: unknown key"):
            self._net(make_network)

    def test_photo_settings_on_non_photo_reaction(self, make_network):
        config = {
            "reactions": {"reaction": {"H.H__H2": {"photo": {"pi_database": "verner"}}}}
        }

        with pytest.raises(ParserError, match="only valid for photo reactions"):
            self._net(make_network, config=config)

    def test_settings_for_unknown_reaction_are_reported(self, make_network):
        config = {
            "reactions": {
                "reaction": {
                    "H.H__H2": {"t_cutoff": "extrapolate"},
                    "He.H__HeH": {"t_cutoff": "clip"},
                    "C.O__CO": {"t_cutoff": "clip"},
                }
            }
        }

        with pytest.raises(ParserError) as info:
            self._net(make_network, config=config)

        message = str(info.value)
        assert 'network.reactions.reaction."He.H__HeH"' in message
        assert 'network.reactions.reaction."C.O__CO"' in message
        assert "H.H__H2" not in message

    def test_settings_for_known_reactions_pass(self, make_network):
        config = {"reactions": {"reaction": {"H.H__H2": {"t_cutoff": "clip"}}}}

        assert self._net(make_network, config=config).config.reactions.reaction


class TestNetworkKeywordSections:
    """Network's keywords are the [network] keys, named and nested as in the file."""

    NET = "H + H -> H2 [10,1000] 1e-10\nH2 -> H + H [10,1000] 1e-10\n"

    def _net(self, make_network, **kwargs):
        return make_network(self.NET, name="n.dat", funcfile=False, **kwargs)

    def test_signature_mirrors_network_table(self):
        import inspect

        from jaff import Network

        params = list(inspect.signature(Network.__init__).parameters)

        assert params[1:] == [
            "fname",
            "config",
            "strict",
            "label",
            "funcfile",
            "expand_nuclei",
            "state_variables",
            "analytic_jacobian",
            "cooling_jacobian",
            "reactions",
            "radiation",
            "dust",
            "thermodynamics",
        ]

    def test_every_network_key_is_a_keyword(self):
        import inspect

        from jaff import Network

        params = inspect.signature(Network.__init__).parameters

        assert set(NetworkConfig.model_fields) <= set(params)

    def test_reactions_dict(self, make_network):
        net = self._net(
            make_network,
            reactions={"t_cutoff": "clip", "photo": {"use_proxy_photoreaction": False}},
        )

        assert net.config.reactions.t_cutoff == "clip"
        assert net.config.reactions.photo.use_proxy_photoreaction is False

    def test_reactions_model(self, make_network):
        net = self._net(make_network, reactions=ReactionsConfig(t_cutoff="clip"))

        assert net.config.reactions.t_cutoff == "clip"

    def test_reactions_keyword_merges_over_jaff_toml(self, make_network, tmp_path):
        (tmp_path / "jaff.toml").write_text(
            '[network.reactions]\nduplicate_policy = "preserve-last"\n'
        )

        net = self._net(make_network, reactions={"t_cutoff": "clip"})

        assert net.config.reactions.duplicate_policy == "preserve-last"
        assert net.config.reactions.t_cutoff == "clip"

    def test_thermodynamics_dict(self, make_network):
        net = self._net(make_network, thermodynamics={"eos": {"gamma": 1.4}})

        assert net.config.thermodynamics.eos.gamma == pytest.approx(1.4)

    def test_thermodynamics_model_keeps_eos_type(self, make_network, tmp_path):
        from jaff.physics.thermodynamics.eos.config import IdealEosConfig

        (tmp_path / "jaff.toml").write_text(
            '[network.thermodynamics.eos]\ntype = "multi_gamma"\n'
        )

        net = self._net(
            make_network,
            thermodynamics=ThermodynamicsConfig(eos=IdealEosConfig(gamma=1.4)),
        )

        assert net.config.thermodynamics.eos.type == "ideal"
        assert net.config.thermodynamics.eos.gamma == pytest.approx(1.4)

    def test_dust_model(self, make_network):
        assert self._net(make_network, dust=DustConfig(rv=4.0)).config.dust.rv == 4.0

    @pytest.mark.parametrize(
        "old",
        [
            "radiation_props",
            "dust_props",
            "eos_props",
            "duplicate_policy",
            "use_proxy_photoreaction",
        ],
    )
    def test_old_keywords_are_gone(self, make_network, old):
        with pytest.raises(TypeError, match=old):
            self._net(make_network, **{old: None})


class TestNetworkFiles:
    """The network and ``.jfunc`` files: ``filepath`` stored, ``filename`` derived."""

    NET = "H + H -> H2 [10,1000] 1e-10\nH2 -> H + H [10,1000] 1e-10\n"

    def test_network_file(self, make_network, tmp_path):
        net = make_network(self.NET, name="n.dat")

        assert net.filepath == (tmp_path / "n.dat").resolve()
        assert net.filename == "n.dat"

    def test_predefined_network_file(self):
        net = Network("h_photoionization")

        assert (
            net.filepath == (NETWORKS_DIR / "h_photoionization" / "h_photo.jet").resolve()
        )
        assert net.filename == "h_photo.jet"

    def test_jfunc_found_next_to_the_network(self, make_network, tmp_path):
        (tmp_path / "n.jfunc").write_text("@function f(x)\n@return x\n")

        net = make_network(self.NET, name="n.dat")

        assert net.prescriptions.filepath == tmp_path / "n.jfunc"
        assert net.prescriptions.filename == "n.jfunc"
        assert "f" in net.prescriptions

    def test_jfunc_given_explicitly(self, make_network, tmp_path):
        jfunc = tmp_path / "other.jfunc"
        jfunc.write_text("@function g(x)\n@return x\n")

        net = make_network(self.NET, name="n.dat", funcfile=jfunc)

        assert net.prescriptions.filepath == jfunc
        assert "g" in net.prescriptions

    def test_explicit_jfunc_must_exist(self, make_network, tmp_path):
        with pytest.raises(FileNotFoundError, match="missing.jfunc"):
            make_network(self.NET, name="n.dat", funcfile=tmp_path / "missing.jfunc")

    @pytest.mark.parametrize("funcfile", [True, False])
    def test_no_jfunc(self, make_network, funcfile):
        net = make_network(self.NET, name="n.dat", funcfile=funcfile)

        assert net.prescriptions.filepath is None
        assert net.prescriptions.filename is None

    def test_network_spec_is_gone(self, make_network):
        import jaff
        import jaff.core
        import jaff.core.network

        assert not hasattr(make_network(self.NET, name="n.dat"), "spec")
        for module in (jaff, jaff.core, jaff.core.network):
            assert not hasattr(module, "NetworkSpec")

    def test_label_is_the_setting_else_the_file_stem(self, make_network):
        assert make_network(self.NET, name="n.dat").label == "n"
        assert make_network(self.NET, name="n.dat", label="mine").label == "mine"


class TestModelLayers:
    """A config model given as a layer keeps what it says, whichever way it comes in."""

    NET = "H + H -> H2 [10,1000] 1e-10\nH2 -> H + H [10,1000] 1e-10\n"

    def test_eos_model_keeps_its_type_in_a_config_layer(self, make_network):
        from jaff.physics.thermodynamics.eos.config import MultiGammaEosConfig

        eos = MultiGammaEosConfig(default_gamma=1.4, gamma_map={"H2": 1.4})
        layer = NetworkConfig(thermodynamics=ThermodynamicsConfig(eos=eos))

        net = make_network(self.NET, name="n.dat", config=layer)

        assert net.config.thermodynamics.eos.type == "multi_gamma"

    def test_model_inside_a_dict_layer(self, make_network):
        net = make_network(
            self.NET,
            name="n.dat",
            config={"reactions": ReactionsConfig(t_cutoff="extrapolate")},
        )

        assert net.config.reactions.t_cutoff == "extrapolate"

    def test_jaff_file_rejected_before_reading_config(self, tmp_path):
        from jaff import Network

        (tmp_path / "n.jaff").write_bytes(b"")
        (tmp_path / "jaff.toml").write_text("[network]\nbogus = 1\n")

        with pytest.raises(ParserError, match="loading .jaff files is not supported"):
            Network(str(tmp_path / "n.jaff"))
