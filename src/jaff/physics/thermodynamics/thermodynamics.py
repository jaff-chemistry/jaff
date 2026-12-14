# ABOUTME: Thermodynamics: per-network dE/dt and dT/dt expressions plus the lazily
# ABOUTME: built equation of state (eos) they are derived from

from __future__ import annotations

from functools import cached_property, partial
from typing import TYPE_CHECKING, Any, Callable

from sympy import Expr, Float, diff

from ...core.prescription import PluginPrescription, Prescriptions
from .config import ThermodynamicsConfig
from .eos import EosFactory
from .internal_energy import DEDt, InternalEnergy
from .specie_thermodynamics import SpecieThermodynamics

if TYPE_CHECKING:
    from ...core import Network

#: The role of the global heating/cooling rates.
HEATING_COOLING = "heating_cooling_rate"


class Thermodynamics:
    """Thermal state equations of a network: heating rates, EOS and ``dT/dt``.

    Bound to one :class:`~jaff.core.network.Network`; reachable as
    ``net.thermodynamics``. All attributes are built lazily on first access and
    cached.

    Attributes
    ----------
    config : ThermodynamicsConfig
        The ``[network.thermodynamics]`` settings it was built with (read-only).
    eos : InternalEnergy
        Internal energy for the configured equation of state (``config.eos``;
        an ideal gas with ``gamma = 1.6666666666667`` by default).
    heating_cooling : Prescriptions
        The non-reactive heating/cooling rates [erg cm⁻³ s⁻¹; negative cools], one
        prescription each: the ``.jfunc`` ``heatingCoolingRate`` (when defined), then
        every ``heating_cooling_rate`` entry, by name (its ``name``, else its ``type``).
        Also found in ``net.prescriptions``.
    dEdt_extra : DEDt
        Non-reactive heating/cooling rate: the total of :attr:`heating_cooling`
        (``0`` when empty) [erg cm⁻³ s⁻¹].
    dTdt_extra : sympy.Expr
        ``Ė_extra / (∂E/∂T)`` [K s⁻¹].

    Notes
    -----
    ``E = E(T, n)`` is the volumetric internal energy :attr:`eos`. The
    temperature rates follow from ``Ė = ∂E/∂T · Ṫ + Σ_i ∂E/∂n_i · ṅ_i``:

    ```
    dTdt_chemical = (Ė_chemical − Σ_i ∂E/∂n_i · ṅ_i) / (∂E/∂T)
    dTdt_extra    =  Ė_extra / (∂E/∂T)
    dTdt_tot      = (Ė_tot − Σ_i ∂E/∂n_i · ṅ_i) / (∂E/∂T)
    ```

    Only reactions change the particle numbers, so the composition term
    ``Σ_i ∂E/∂n_i · ṅ_i`` belongs to the chemical part.

    The rates built from the reactions, :meth:`dEdt_chemical`, :meth:`dEdt_tot`,
    :meth:`dTdt_chemical` and :meth:`dTdt_tot`, are methods taking the form of the
    reaction rates in them: ``"expanded"`` (default) writes each rate coefficient
    out, ``"reduced"`` uses its symbol ``krate[r]`` (see
    :class:`~jaff.core.reaction.Rate`).

    :class:`~jaff.physics.thermodynamics.internal_energy.DEDt` wraps a
    volumetric rate and offers the same forms as
    :class:`~jaff.physics.thermodynamics.internal_energy.InternalEnergy`
    (``volumetric``, ``specific``, ``per_particle``, ``molar``, or
    ``normaliser(form)``); its normalised forms are time derivatives of the
    normalised energies (quotient rule with ``ρ̇`` and ``ṅ_tot``). Energies or
    rates of exactly the same class and network support ``+`` and ``-``.

    The code generator uses :attr:`eos` to form the energy column of the
    Jacobian by the chain rule ``∂ẋ/∂e = (∂ẋ/∂T) / (∂e/∂T)``, with ``e`` the
    EOS in the chosen normalisation.

    Examples
    --------
    >>> from jaff import Network
    >>> net = Network("COthin")
    >>> th = net.thermodynamics
    >>> net.config.thermodynamics.eos
    IdealEosConfig(type='ideal', gamma=1.6666666666667)
    >>> th.eos.per_particle.simplify()  # 3/2 k_B T [erg]
    2.0709734999999e-16*tgas
    >>> th.dEdt_tot().volumetric  # COthin has no reaction energies or heatingcoolingrate
    0

    Choose another EOS with ``thermodynamics={"eos": ...}`` (or a
    ``[network.thermodynamics.eos]`` table in the config):

    >>> net = Network("COthin", thermodynamics={"eos": {"type": "ideal", "gamma": 1.4}})
    >>> net.thermodynamics.eos.per_particle.simplify()  # k_B T / (gamma - 1)
    3.4516225e-16*tgas
    """

    def __init__(
        self,
        net: Network,
        config: ThermodynamicsConfig,
    ):
        """Bind the thermodynamics to a network and its settings.

        Parameters
        ----------
        net : Network
            Network whose reactions and symbols are used.
        config : ThermodynamicsConfig
            The ``[network.thermodynamics]`` table; :class:`~jaff.core.Network`
            passes ``net.config.thermodynamics``.
        """
        self.net: Network = net
        self.config: ThermodynamicsConfig = config
        self._by_form: dict[tuple[str, str], Any] = {}
        self.heating_cooling: Prescriptions = self._heating_cooling()
        net.prescriptions.attach(self.heating_cooling)
        supported = SpecieThermodynamics.supports(config.eos)
        for specie in net.species:
            specie.thermodynamics = (
                SpecieThermodynamics(specie, config.eos) if supported else None
            )

    def _heating_cooling(self) -> Prescriptions:
        """The ``.jfunc`` ``heatingCoolingRate`` (claimed), then one per plugin entry."""
        from .heating_cooling_rate import heating_cooling_rate_function

        heating_cooling = Prescriptions(self.net.prescriptions.claim(HEATING_COOLING))
        for entry in self.config.heating_cooling_rate:
            plugin = heating_cooling_rate_function(entry.type)
            heating_cooling.add(
                PluginPrescription(
                    self.net,
                    entry.resolved_name,
                    partial(plugin.heating_cooling_rate, self.net, entry.params),
                    kind=HEATING_COOLING,
                    settings=entry.params,
                )
            )

        return heating_cooling

    def _cached(self, name: str, form: str, build: Callable[[], Any]) -> Any:
        """*build()* once per (*name*, *form*); *form* is checked first."""
        from ...core.reaction.rate import check_form  # core imports physics

        check_form(form)
        key = (name, form)
        if key not in self._by_form:
            self._by_form[key] = build()

        return self._by_form[key]

    def dEdt_chemical(self, form: str = "expanded") -> DEDt:
        """Chemical heating/cooling rate ``Σ_r dE_r F_r`` [erg cm⁻³ s⁻¹].

        Parameters
        ----------
        form : {"expanded", "reduced"}, optional
            Form of the reaction rates ``F_r`` (see
            :class:`~jaff.core.reaction.Rate`), by default ``"expanded"``.
            Cached per form.

        Returns
        -------
        DEDt

        Raises
        ------
        ValueError
            If *form* is unknown.
        """
        return self._cached("dEdt_chemical", form, lambda: self._get_dEdt_chemical(form))

    @cached_property
    def dEdt_extra(self) -> DEDt:
        """Non-reactive heating/cooling rate [erg cm⁻³ s⁻¹].

        The total of :attr:`heating_cooling`: the ``.jfunc`` ``heatingCoolingRate``
        plus every ``[network.thermodynamics] heating_cooling_rate`` entry.
        """
        return self._get_dEdt_extra()

    def dEdt_tot(self, form: str = "expanded") -> DEDt:
        """Total heating/cooling rate, ``dEdt_chemical + dEdt_extra``.

        Parameters
        ----------
        form : {"expanded", "reduced"}, optional
            Form of the reaction rates (see :meth:`dEdt_chemical`), by default
            ``"expanded"``.  Cached per form.

        Returns
        -------
        DEDt

        Raises
        ------
        ValueError
            If *form* is unknown.
        """

        def build() -> DEDt:
            chemical = self.dEdt_chemical(form).volumetric
            return DEDt(chemical + self.dEdt_extra.volumetric, self.net, form)

        return self._cached("dEdt_tot", form, build)

    @cached_property
    def eos(self) -> InternalEnergy:
        """Internal energy of the network for its configured EOS (built once).

        Returns
        -------
        InternalEnergy
            Built by :class:`EosFactory` from ``config.eos``.
        """
        return EosFactory(self.net, self.config.eos).generate()

    @cached_property
    def dE_dT(self) -> Expr:
        """``∂E/∂T`` of the EOS volumetric internal energy [erg cm⁻³ K⁻¹].

        The heat capacity per volume at fixed densities; templates print it with
        ``$$JAFF SUB eos_dt`` (:meth:`Codegen.get_eos_dt
        <jaff.codegen.Codegen.get_eos_dt>`).
        """
        return diff(self.eos.volumetric, self.net.symbols.tgas)

    @cached_property
    def _de_dn(self) -> list[Expr]:
        """``∂E/∂n_i`` of the EOS volumetric internal energy, per species."""
        sym = self.net.symbols
        energy = self.eos.volumetric

        return [diff(energy, sym.ndens[i]) for i in range(self.net.species.count)]

    def _composition_rate(self, form: str) -> Expr:
        """``Σ_i ∂E/∂n_i · ṅ_i``: energy needed to keep T fixed as n changes.

        Only reactions change particle numbers, so this term belongs to the
        chemical part of ``Ṫ``.  Cached per *form* of the rates.
        """
        return self._cached(
            "composition",
            form,
            lambda: self.net.kinetics.weighted_rate(self._de_dn, form=form),
        )

    def dTdt_chemical(self, form: str = "expanded") -> Expr:
        """Temperature rate from the chemistry [K s⁻¹].

        ``(Ė_chemical − Σ_i ∂E/∂n_i · ṅ_i) / (∂E/∂T)``: the heat released by
        reactions plus the effect of the reactions changing the particle number
        sharing the thermal energy ``E = E(T, n)``.

        Parameters
        ----------
        form : {"expanded", "reduced"}, optional
            Form of the reaction rates (see :meth:`dEdt_chemical`), by default
            ``"expanded"``.  Cached per form.

        Returns
        -------
        Expr

        Raises
        ------
        ValueError
            If *form* is unknown.
        """
        return self._cached(
            "dTdt_chemical",
            form,
            lambda: (
                (self.dEdt_chemical(form).volumetric - self._composition_rate(form))
                / self.dE_dT
            ),
        )

    @cached_property
    def dTdt_extra(self) -> Expr:
        """Temperature rate from non-reactive heating/cooling [K s⁻¹].

        ``Ė_extra / (∂E/∂T)``: these mechanisms depend on the local densities but
        do not change them, so there is no composition term.
        """
        return self.dEdt_extra.volumetric / self.dE_dT

    def dTdt_tot(self, form: str = "expanded") -> Expr:
        """Total temperature rate ``(Ė_tot − Σ_i ∂E/∂n_i · ṅ_i) / (∂E/∂T)`` [K s⁻¹].

        Equal to ``dTdt_chemical + dTdt_extra``, built as a single fraction.

        Parameters
        ----------
        form : {"expanded", "reduced"}, optional
            Form of the reaction rates (see :meth:`dEdt_chemical`), by default
            ``"expanded"``.  Cached per form.

        Returns
        -------
        Expr

        Raises
        ------
        ValueError
            If *form* is unknown.
        """
        return self._cached(
            "dTdt_tot",
            form,
            lambda: (
                (self.dEdt_tot(form).volumetric - self._composition_rate(form))
                / self.dE_dT
            ),
        )

    def temperature_derivatives(self, energy: str) -> tuple[Expr, tuple[Expr, ...]]:
        """How the temperature responds to the evolved energy and the densities.

        With ``e = eos.normaliser(energy)`` evolved instead of ``T``, the
        temperature is ``T(e, n)``; from the EOS:

        ```text
        ∂T/∂e        = 1 / (∂e/∂T)
        ∂T/∂n_j |_e  = −(∂e/∂n_j) / (∂e/∂T)
        ```

        These are the chain-rule factors of a Jacobian whose equations are
        written in ``T`` but whose state holds ``e``.

        Parameters
        ----------
        energy : str
            Form of the evolved internal energy: ``"volumetric"``,
            ``"specific"``, ``"per_particle"`` or ``"molar"``.

        Returns
        -------
        tuple
            ``(∂T/∂e, (∂T/∂n_0, ∂T/∂n_1, ...))``, one density term per species,
            as functions of ``T`` and the densities.

        Raises
        ------
        ValueError
            If *energy* is not one of the forms above.
        """
        e = self.eos.normaliser(energy)
        sym = self.net.symbols
        de_dT = diff(e, sym.tgas)
        dT_dn = tuple(
            -diff(e, sym.ndens[j]) / de_dT for j in range(self.net.species.count)
        )

        return 1 / de_dT, dT_dn

    def _get_dEdt_chemical(self, form: str) -> DEDt:
        """Build the chemical heating rate from the reactions.

        Each reaction's term is ``reaction.energy.change(form)``: its energy
        change per event times its rate, averaged over the radiation bands when
        the energy change depends on the photon energy ``ph_E``.

        Returns
        -------
        DEDt
            ``Σ_r dE_r · k_r · Π n_reactants`` as a volumetric rate.
        """
        dEdt = Float(0.0)
        for r in self.net.reactions:
            dEdt += r.energy.change(form)

        return DEDt(dEdt, self.net, form)

    def _get_dEdt_extra(self) -> DEDt:
        """Build the non-reactive heating rate: the total of :attr:`heating_cooling`.

        Returns
        -------
        DEDt
            The sum of the heating/cooling prescriptions (zero when there are none),
            with every rate-coefficient reference (``rc_<N>``, ``rc[<s>]``) resolved.
        """
        dEdt = self.heating_cooling.total()

        return DEDt(self.net.reactions.resolve_rate_references(dEdt), self.net)
