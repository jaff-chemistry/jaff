# ABOUTME: ISM cooling and heating (TIGRESS-NCR and RIGEL rates) for a network of H, H+ and e-,
# ABOUTME: optionally with equilibrium H2 and CO (heating_cooling_rate.type = "ism_cooling")
"""ISM cooling and heating for hydrogen photochemistry, as used by Quokka.

The rates are those of TIGRESS-NCR (NCR; Kim et al. 2023) and RIGEL (Deng et al. 2024),
with metals at fixed abundances times the metallicity. The network needs H, H+ and e-.

Clamps are written with ``Max``, not ``Piecewise``: SymPy takes minutes to simplify a
``Piecewise`` whose condition contains another one.

Free symbols that the generated code must supply: ``G0``, the FUV field (Habing units);
``rho_gas``, the gas density (g cm^-3, with ``molecules``); ``ism_metallicity`` (solar);
``cr_ionization_rate_HI`` (s^-1); ``cmb_temperature`` (K, 0 turns the CMB floor off);
``shielding_length_max`` (cm) and ``molecular_temperature`` (K) with ``molecules``;
``recombination_temperature_dependent`` and the ``*_switch`` factors (1 on, 0 off).
"""

from __future__ import annotations

from typing import Any, cast

from sympy import (
    Expr,
    Function,
    Max,
    Min,
    Piecewise,
    Rational,
    S,
    Symbol,
    exp,
    log,
    pi,
    sqrt,
)

from jaff.physics import constants
from jaff.physics.thermodynamics.heating_cooling_rate import (
    HeatingCoolingRateFunction,
    HeatingCoolingRateParams,
    register,
)
from jaff.physics.units import eV_to_erg

kB = float(constants.k_B.cgs.value)
eV = eV_to_erg(1.0)
x_C_tot = 1.6e-4  # carbon abundance per H at solar metallicity
x_O_tot = 3.2e-4  # oxygen abundance per H at solar metallicity
ne_floor = 1.0e-30  # floor of the electron density (cm^-3): finite rates without gas
E_CR = 1.6022e-11  # heat per cosmic-ray ionization (erg)
G_newton = 6.67428e-8  # gravitational constant (cgs), the value Quokka uses
sigma_d = 1.0e-21  # dust cross section per H for the FUV (cm^2) at solar metallicity
habing_to_draine = 1.0 / 1.7
f_ortho = 0.75  # ortho fraction of H2 (ortho:para = 3:1)
f_para = 0.25

# Table function of the CO cooling, supplied with the generated code
co_cooling_interp: Any = Function("co_cooling_interp")

# Inputs of the generated code
G0 = Symbol("G0")
cmb_temperature = Symbol("cmb_temperature")
cr_heating_switch = Symbol("cr_heating_switch")
cr_ionization_rate_HI = Symbol("cr_ionization_rate_HI")
energy_switch = Symbol("energy_switch")
fine_structure_cooling_switch = Symbol("fine_structure_cooling_switch")
grain_recombination_cooling_switch = Symbol("grain_recombination_cooling_switch")
ion_ff_cooling_switch = Symbol("ion_ff_cooling_switch")
ism_metallicity = Symbol("ism_metallicity")
lya_cooling_switch = Symbol("lya_cooling_switch")
molecular_temperature = Symbol("molecular_temperature")
nebular_cooling_switch = Symbol("nebular_cooling_switch")
pe_heating_switch = Symbol("pe_heating_switch")
recombination_cooling_switch = Symbol("recombination_cooling_switch")
recombination_temperature_dependent = Symbol("recombination_temperature_dependent")
rho_gas = Symbol("rho_gas")
shielding_length_max = Symbol("shielding_length_max")


def _fit(x: Expr, *coefficients: float) -> Expr:
    """10 to the polynomial of *x* with these *coefficients*, lowest order first."""
    total: Expr = S.Zero
    for c in reversed(coefficients):
        total = c + x * total

    return 10**total


def _alpha_b(tgas: Expr) -> Expr:
    """Case B recombination coefficient [cm^3 s^-1];
    recombination_temperature_dependent = 0 makes it the constant 2.63e-13."""
    return 2.63e-13 * (tgas / 1.0e4) ** (-0.7 * recombination_temperature_dependent)


def _lya_cooling(nHI: Expr, ne: Expr, tgas: Expr) -> Expr:
    """Ly-alpha cooling by collisional excitation of HI (NCR Eq. 42)"""
    T4 = tgas / 1.0e4
    k12 = 5.31e-8 * T4**0.15 / (1 + (T4 / 5) ** 0.65) * exp(-11.84 / T4)
    return 10.2 * eV * nHI * ne * k12


def _nebular_cooling(nHp: Expr, ne: Expr, tgas: Expr) -> Expr:
    """Nebular metal-line cooling in ionized gas (NCR Eq. 47)"""
    T4 = tgas / 1.0e4
    lnT4 = log(T4)
    fneb = _fit(lnT4, 0.692, -0.586, 0.816, -0.505, 0.118, 7.66e-3, -5.08e-3)
    denom = sqrt(T4) * (1 + 0.12 * (ne / 100) ** (0.38 - 0.12 * lnT4))
    return ism_metallicity * ne * nHp * 3.68e-23 * exp(-3.86 / T4) * fneb / denom


def _grain_recombination_cooling(nHI: Expr, nHp: Expr, ne: Expr, tgas: Expr) -> Expr:
    """Cooling by electron recombination on small grains and PAHs (NCR Sect. 4.6.3,
    WD01 Eq. 45), G0 in Habing units"""
    x = G0 * sqrt(tgas) / ne + 50
    lnx = log(x)
    return (
        1.0e-28
        * ism_metallicity
        * ne
        * (nHI + nHp)
        * tgas ** (0.4535 + 2.234 / lnx)
        * exp(-6.266 + (1.442 - 0.05089 * lnx) * lnx)
    )


def _pe_heating(nHI: Expr, nHp: Expr, ne: Expr, tgas: Expr) -> Expr:
    """Photoelectric heating (RIGEL Eqs. A.8-A.9), with the fit's temperature capped
    at 1e4 K"""
    Tt = Piecewise((tgas, tgas < 1.0e4), (1.0e4, True))
    psi = G0 * sqrt(Tt) / (0.5 * ne)
    eps = 0.0487 / (1 + 0.004 * psi**0.73) + 0.0365 * (Tt / 1.0e4) ** 0.7 / (
        1 + 2.0e-4 * psi
    )
    return 1.3e-24 * 0.68 * ism_metallicity * G0 * eps * (nHI + nHp)


def _recombination_free_free_cooling(tgas: Expr, n_Hj: Expr, n_e: Expr) -> Expr:
    """Recombination cooling (Krumholz et al. 2007, none below 100 K) and free-free
    cooling (Frazer and Heitsch 2019, without their metal-line term) with the network
    electrons"""
    recombination_cooling = (
        recombination_cooling_switch
        * Piecewise((0.0, tgas < 100), (6.1e-10 * kB * tgas * tgas ** (-0.89), True))
        * n_e
        * n_Hj
    )
    ff_cooling = ion_ff_cooling_switch * 1.3 * 1.427e-27 * sqrt(tgas) * n_e * n_Hj
    return recombination_cooling + ff_cooling


def _jeans_pressure(nH0: Expr, nHp: Expr, tgas: Expr) -> Expr:
    """Gas pressure (erg cm^-3) of the Jeans length, rho_gas times the isothermal sound
    speed squared, at T_J = min(T, 40 K), with the particles of the network (n_H0 + n_H+
    + n_e, n_e = n_H+)"""
    return kB * Min(tgas, 40.0) * (nH0 + 2 * nHp)


def _shielding_length(pressure: Expr) -> Expr:
    """Shielding length L = min(L_J, shielding_length_max) [cm], with the Jeans length
    L_J = c_s sqrt(pi / (G rho))"""
    return Min(sqrt(pi * pressure / G_newton) / rho_gas, shielding_length_max)


def _shielding_optical_depth(nH: Expr, L: Expr) -> Expr:
    """Dust optical depth of the shielding column, tau_c = sigma_d Z' n_H L, kept
    above 1e-300 so that s stays finite"""
    return Max(sigma_d * ism_metallicity * nH * L, 1.0e-300)


def _h2_fraction(nH: Expr, tgas: Expr, tauc: Expr) -> Expr:
    """H2 fraction f_H2 = 2 n_H2 / n_H0 (Krumholz, McKee and Tumlinson 2009; McKee and
    Krumholz 2010) with the local column tau_c, chi = 71 G0' / n_H with G0' in Draine
    units, times the warm-gas taper 1 / (1 + (T / T_mol)^8)"""
    chi = 71 * habing_to_draine * G0 / Max(nH, 1.0e-10)
    s = log(1 + 0.6 * chi + 0.01 * chi**2) / (0.6 * tauc)
    fkmt = Max(1 - 0.75 * s / (1 + 0.25 * s), 0.0)
    taper = 1 / (1 + (tgas / molecular_temperature) ** 8)
    return fkmt * taper


def _co_density(nH0: Expr, nH: Expr, fH2: Expr, tauc: Expr) -> Expr:
    """CO density n_CO = x_CO n_H [cm^-3] (TIGRESS-NCR Eqs. 25-26): x_CO = x_C,tot Z'
    f_H2 (nH0 / n_H) / (1 + (n_crit / n_H)^2), with the CR rate in units of 1e-16 s^-1
    clamped to the fit range [0.1, 10] and chi_CO = G0' exp(-tau_c)"""
    xi16 = Min(Max(cr_ionization_rate_HI / 1.0e-16, 0.1), 10.0)
    chico = habing_to_draine * G0 * exp(-tauc)
    ncrit = (4.0e3 * ism_metallicity / xi16**2) ** (chico ** Rational(1, 3)) * (
        50 * xi16 / ism_metallicity**1.4
    )
    return x_C_tot * ism_metallicity * fH2 * nH0 / (1 + (ncrit / Max(nH, 1.0e-10)) ** 2)


def _molecular_electron_density(nH: Expr, nHp: Expr, F: Expr, tgas: Expr) -> Expr:
    """Electrons from cosmic rays in molecular gas, n_H x_e,mol [cm^-3] (Draine 2011
    Eq. 16.25, as TIGRESS-NCR get_xe_mol): the CR ions recombine dissociatively. F =
    f_H2 nH0 / n_H is the fraction of H nuclei in H2; xe = n_H+ / n_H."""
    k1619 = 1.0e-7 * (tgas / 100) ** (-0.5)
    xe = nHp / Max(nH, 1.0e-300)
    phis = (1 - xe / 1.2006) * 0.67 / (1 + xe / 0.05)
    xS = 5.3e-6 * ism_metallicity
    Acoef = k1619 * (1 + 1.0e-9 * 5.3e-6 / 1.0e-14)
    Bcoef = 1.0e-14 * ism_metallicity + 1.0e-9 * xS
    return (
        F
        * (
            sqrt(Bcoef**2 * nH**2 + 4 * Acoef * cr_ionization_rate_HI * (1 + phis) * nH)
            - Bcoef * nH
        )
        / (2 * k1619)
    )


def _co_cooling(
    nCO: Expr, nHI: Expr, nH2: Expr, ne: Expr, tgas: Expr, dvdr: Expr
) -> Expr:
    """CO rotational cooling (Omukai et al. 2010, as Athena++ Thermo::CoolingCOR of M.
    Gong, BSD-3): co_cooling_interp (tables.hpp) gives the cooling per CO molecule
    from the LVG column N_CO,eff = n_CO / |dv/dr| and the colliders n_eff = n_H2 +
    1.75 T^(1/4) n_HI + 680.1 T^(-1/4) n_e, with T capped at 2000 K"""
    Tc = Min(tgas, 2000.0)
    Troot4 = Tc**0.25
    neff = nH2 + 1.75 * Troot4 * nHI + 680.1 / Troot4 * ne
    return nCO * co_cooling_interp(Tc, nCO / Max(dvdr, 1.0e-300), neff)


def _h2_cooling(nHI: Expr, nH2: Expr, nHp: Expr, ne: Expr, tgas: Expr) -> Expr:
    """H2 ro-vibrational cooling (Glover and Abel 2008 Table 8, ortho:para = 3:1, H2-e
    and H2-H+ from Glover 2015, as Athena++ Thermo::CoolingH2), colliders HI, H2, H+
    and e (no He), T capped at 6000 K; below 10 K the 10 K value times exp[-510 K (1/T
    - 1/10 K)], and the H2-e term below 100 K extended in the same way"""
    Tc = Min(Max(tgas, 10.0), 6000.0)
    l1 = log(Tc / 1.0e3) / log(10.0)
    # Generated code evaluates every branch, so each fit gets the temperature clamped to
    # its own range (equal to Tc where the branch is used): outside it, a fit can overflow
    l1a = log(Min(Tc, 100.0) / 1.0e3) / log(10.0)
    l1b = log(Min(Max(Tc, 100.0), 1000.0) / 1.0e3) / log(10.0)
    l1c = log(Max(Tc, 1000.0) / 1.0e3) / log(10.0)
    lam_HI = Piecewise(
        (
            _fit(l1a, -16.818342, 37.383713, 58.145166, 48.656103, 20.159831, 3.8479610),
            Tc < 100,
        ),
        (
            _fit(
                l1b, -24.311209, 3.5692468, -11.332860, -27.850082, -21.328264, -4.2519023
            ),
            Tc < 1000,
        ),
        (
            _fit(
                l1c, -24.311209, 4.6450521, -3.7209846, 5.9369081, -5.5108049, 1.5538288
            ),
            True,
        ),
    )
    lam_H2 = _fit(
        l1, -23.962112, 2.09433740, -0.77151436, 0.43693353, -0.14913216, -0.033638326
    )
    lam_Hp = _fit(
        l1, -22.089523, 1.5714711, 0.015391166, -0.23619985, -0.51002221, 0.32168730
    )
    # The H2-e fit (Glover 2015) diverges below ~30 K (log10 lam_e = -14 at 30 K, +645 at
    # 10 K, against -26 at 100 K): below 100 K, the 100 K value times
    # exp[-510 K (1/T - 1/100 K)]
    T_fit = Max(Tc, 100.0)
    lea = log(Min(T_fit, 500.0) / 1.0e3) / log(10.0)
    leb = log(Max(T_fit, 500.0) / 1.0e3) / log(10.0)
    lam_e = Piecewise(
        (
            _fit(
                lea,
                -21.928796,
                16.815730,
                96.743155,
                343.19180,
                734.71651,
                983.67576,
                801.81247,
                364.14446,
                70.609154,
            ),
            T_fit < 500,
        ),
        (
            _fit(
                leb,
                -22.921189,
                1.6802758,
                0.93310622,
                4.0406627,
                -4.7274036,
                -8.8077017,
                8.9167183,
                6.4380698,
                -6.3701156,
            ),
            True,
        ),
    ) * exp(-510 * (1 / Tc - 1 / T_fit))
    Gn0 = lam_HI * nHI + lam_H2 * nH2 + lam_Hp * nHp + lam_e * ne
    T3 = Tc / 1.0e3
    GLTE = (
        9.5e-22 * T3**3.76 / (1 + 0.12 * T3**2.1) * exp(-((0.13 / T3) ** 3))
        + 3.0e-24 * exp(-0.51 / T3)
        + 6.7e-19 * exp(-5.86 / T3)
        + 1.6e-18 * exp(-11.7 / T3)
    )
    rate = GLTE / (1 + GLTE / Max(Gn0, 1.0e-100))
    below = Piecewise((exp(-510 * (1 / tgas - 0.1)), tgas < 10), (1.0, True))
    return nH2 * rate * below


def _cii_cooling(nCp: Expr, nHI: Expr, nH2: Expr, ne: Expr, tgas: Expr) -> Expr:
    """C II 158 micron cooling with molecules: coolant n_C+, collision partners e, HI
    and H2 (H2 rates: Wiesenfeld and Goldsmith 2014 below 500 K, Glover and Jappsen
    2007 above, as Athena++ q10CII_)"""
    A10 = 2.3e-6
    E10 = 1.26e-14
    T2 = tgas / 100
    k10e = 4.53e-8 * sqrt(1.0e4 / tgas)
    k10HI = 7.58e-10 * T2 ** (0.1281 + 0.0087 * log(T2))
    k10H2 = Piecewise(
        (
            f_ortho * (5.33 + 0.11 * T2) * 1.0e-10
            + f_para * (4.43 + 0.33 * T2) * 1.0e-10,
            tgas < 500,
        ),
        ((f_ortho * 3.74757785025e-10 + f_para * 3.88997286356e-10) * tgas**0.07, True),
    )
    q10 = k10e * ne + k10HI * nHI + k10H2 * nH2
    q01 = 2 * q10 * exp(-E10 / (kB * tgas))
    return nCp * q01 / (q01 + q10 + A10) * A10 * E10


def _oi_cooling(nO: Expr, nHI: Expr, nH2: Expr, ne: Expr, tgas: Expr) -> Expr:
    """O I 63 and 146 micron cooling with molecules: coolant n_O, collision partners
    e, HI and H2. The O I-H2 rates are those of TIGRESS-NCR coolingOI (Draine 2011
    errata), not Athena++'s."""
    A10 = 8.910e-05
    A20 = 1.340e-10
    A21 = 1.750e-05
    E10 = 3.144e-14
    E20 = 4.509e-14
    E21 = 1.365e-14
    T2 = tgas / 100
    lnT2 = log(T2)
    k10H2 = f_para * 1.49e-10 * T2 ** (
        0.369 - 0.026 * lnT2
    ) + f_ortho * 1.37e-10 * T2 ** (0.395 - 0.005 * lnT2)
    k20H2 = f_para * 2.37e-10 * T2 ** (
        0.255 + 0.016 * lnT2
    ) + f_ortho * 2.23e-10 * T2 ** (0.284 + 0.035 * lnT2)
    k21H2 = f_para * 2.10e-12 * T2 ** (
        1.117 + 0.070 * lnT2
    ) + f_ortho * 3.00e-12 * T2 ** (0.792 + 0.188 * lnT2)
    q10 = (
        3.57e-10 * T2 ** (0.419 - 0.003 * lnT2) * nHI
        + k10H2 * nH2
        + 5.12e-10 * tgas ** (-0.075) * ne
    )
    q20 = (
        3.19e-10 * T2 ** (0.369 - 0.006 * lnT2) * nHI
        + k20H2 * nH2
        + 4.86e-10 * tgas ** (-0.026) * ne
    )
    q21 = (
        4.34e-10 * T2 ** (0.755 - 0.160 * lnT2) * nHI
        + k21H2 * nH2
        + 1.08e-14 * tgas**0.926 * ne
    )
    q01 = 0.6 * q10 * exp(-E10 / (kB * tgas))
    q02 = 0.2 * q20 * exp(-E20 / (kB * tgas))
    q12 = q21 * exp(-E21 / (kB * tgas)) / 3
    R10 = q10 + A10
    R20 = q20 + A20
    R21 = q21 + A21
    a0 = R10 * R20 + R10 * R21 + q12 * R20
    a1 = q01 * R20 + q01 * R21 + R21 * q02
    a2 = q02 * R10 + q02 * q12 + q12 * q01
    de = a0 + a1 + a2
    return (a1 / de * A10 * E10 + a2 / de * (A20 * E20 + A21 * E21)) * nO


def _electron_density(
    nH0: Expr, nHp: Expr, nCp: Expr, fraction: Expr, tgas: Expr
) -> Expr:
    """Electron density of the rates: the largest of the H+ density, the C+ electrons and
    the cosmic-ray floor sqrt(zeta (1 - fraction) n_H / alpha_B) + n_H x_e,mol, where
    *fraction* of the H nuclei is in H2."""
    nH = nH0 + nHp
    ionized = cr_ionization_rate_HI * Max(1 - fraction, 0.0) * nH / _alpha_b(tgas)
    cr = sqrt(ionized) + _molecular_electron_density(nH, nHp, fraction, tgas)

    return Max(nHp, nCp, cr, ne_floor)


def _ism_rate(nH: Expr, nHj: Expr, tgas: Expr, molecules: bool) -> Expr:
    """Heating minus cooling of the ISM terms, densities clamped at 0.

    The network has no H2 or CO. With *molecules* its neutral hydrogen holds the local
    equilibrium fraction f_H2 = 2 n_H2 / n_H0, and carbon is C+ or CO; without, both are 0.
    """
    nH0 = Max(nH, 0.0)
    nHp = Max(nHj, 0.0)
    nH = nH0 + nHp
    fH2 = nCO = dvdr = S.Zero
    nO = x_O_tot * ism_metallicity * nH0
    if molecules:
        pressure = _jeans_pressure(nH0, nHp, tgas)
        length = _shielding_length(pressure)
        tauc = _shielding_optical_depth(nH, length)
        fH2 = _h2_fraction(nH, tgas, tauc)
        nCO = _co_density(nH0, nH, fH2, tauc)
        nO = Max(nO - nCO, 0.0)
        dvdr = sqrt(pressure / rho_gas) / length
    nHI = (1 - fH2) * nH0
    nH2 = 0.5 * fH2 * nH0
    nCp = x_C_tot * ism_metallicity * nH - nCO
    ne = _electron_density(nH0, nHp, nCp, fH2 * nH0 / Max(nH, 1.0e-300), tgas)

    def cooling(temperature: Expr) -> Expr:
        fine_structure = _cii_cooling(nCp, nHI, nH2, ne, temperature) + _oi_cooling(
            nO, nHI, nH2, ne, temperature
        )
        rate = (
            lya_cooling_switch * _lya_cooling(nHI, ne, temperature)
            + nebular_cooling_switch * _nebular_cooling(nHp, ne, temperature)
            + fine_structure_cooling_switch * fine_structure
            + grain_recombination_cooling_switch
            * _grain_recombination_cooling(nH0, nHp, ne, temperature)
        )
        if molecules:
            rate += _co_cooling(nCO, nHI, nH2, ne, temperature, dvdr)
            rate += _h2_cooling(nHI, nH2, nHp, ne, temperature)
        return rate

    # Each cooling term enters as Lambda(T) - Lambda(T_CMB), so that none cools the gas
    # below T_CMB; at least 1 K, so that cmb_temperature = 0 evaluates no rate at T = 0
    cmb = Piecewise(
        (cooling(Max(cmb_temperature, 1.0)), cmb_temperature > 0), (0.0, True)
    )
    heating = (
        pe_heating_switch * _pe_heating(nH0, nHp, ne, tgas)
        + cr_heating_switch * E_CR * cr_ionization_rate_HI * nH0
    )

    return heating - cooling(tgas) + cmb


class ISMCoolingParams(HeatingCoolingRateParams):
    """Settings of the ISM cooling.

    Attributes
    ----------
    molecules : bool
        Add the cooling by H2 and CO, whose densities are local equilibrium estimates.
        The CO cooling calls a table function, ``co_cooling_interp(T, N_eff, n_eff)``,
        which the user of the generated code supplies.
    """

    molecules: bool = False


@register
class ISMCooling(HeatingCoolingRateFunction):
    """Cooling and heating of the ISM with the rates of TIGRESS-NCR and RIGEL.

    Ly-alpha, nebular metal lines, C II, O I, grain recombination, hydrogen
    recombination and free-free cooling, with photoelectric and cosmic-ray heating
    (``type = "ism_cooling"``), and H2 and CO cooling with ``molecules``.
    """

    name = "ism_cooling"

    @staticmethod
    def config_model() -> type[ISMCoolingParams]:
        return ISMCoolingParams

    def heating_cooling_rate(self, net, params) -> Expr:
        params = cast(ISMCoolingParams, params)
        sym = net.symbols
        nH, nHj, ne = (sym.ndens[net.species[s].index] for s in ("H", "H+", "e-"))
        ism = _ism_rate(nH, nHj, sym.tgas, params.molecules)

        return energy_switch * (ism - _recombination_free_free_cooling(sym.tgas, nHj, ne))
