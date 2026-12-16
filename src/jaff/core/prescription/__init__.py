# ABOUTME: Prescriptions: named pieces of physics (a .jfunc function or a plugin) giving an
# ABOUTME: expression, and Prescriptions, the catalogue that holds them by name
"""Prescriptions: named pieces of physics, from a ``.jfunc`` file or a plugin.

A :class:`Prescription` gives an expression either with its parameters read as
network quantities (:meth:`~Prescription.value`) or with arguments substituted
(:meth:`~Prescription.call`), whichever source defines it: a ``.jfunc`` function, a
plugin entry, or a plugin helper (:func:`register`).  A :class:`Prescriptions`
catalogue holds a set of them by name; the network's index of every one is
``net.prescriptions`` (:class:`~jaff.core.network.NetworkPrescriptions`).
"""

from .helper import HelperPrescription, helpers, register
from .jfunc import JfuncPrescription
from .plugin import PluginPrescription
from .prescription import Prescription
from .prescriptions import Prescriptions

__all__ = [
    "HelperPrescription",
    "JfuncPrescription",
    "PluginPrescription",
    "Prescription",
    "Prescriptions",
    "helpers",
    "register",
]
