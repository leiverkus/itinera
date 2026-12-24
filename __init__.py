# -*- coding: utf-8 -*-
"""Itinera – QGIS plugin entry point."""


def classFactory(iface):
    try:
        import scipy  # noqa: F401
    except ImportError as exc:
        # The QGIS packages of Debian and Ubuntu come without scipy.
        raise ImportError(
            "Itinera needs the Python package scipy, which this QGIS does not "
            "have. On Debian and Ubuntu install it with 'sudo apt install "
            "python3-scipy' and restart QGIS. (%s)" % exc) from exc
    from .plugin import ItineraPlugin
    return ItineraPlugin(iface)
