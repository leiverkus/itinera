# -*- coding: utf-8 -*-
"""The plugin says what to do if QGIS comes without scipy (Debian, Ubuntu)."""

import importlib.util
import sys
from pathlib import Path

import pytest


def test_missing_scipy_is_explained(monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "plugin_entry", str(Path(__file__).resolve().parents[1] / "__init__.py"))
    entry = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(entry)
    monkeypatch.setitem(sys.modules, "scipy", None)      # import scipy now fails
    with pytest.raises(ImportError, match="apt install python3-scipy"):
        entry.classFactory(None)
