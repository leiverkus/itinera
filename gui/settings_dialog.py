# -*- coding: utf-8 -*-
"""Settings dialog for the interactive LCP map tool.

Exposes the same cost function, neighbourhood and maximum-slope choices as the
Processing algorithms (read from ``cost_functions.COST_FUNCTION_LABELS``), so the
two-click tool is no longer hard-wired to Tobler + 8-neighbour.
"""

from qgis.PyQt.QtWidgets import (
    QDialog, QComboBox, QDoubleSpinBox, QFormLayout, QVBoxLayout,
    QDialogButtonBox,
)

from ..core import cost_functions as cf

NEIGHBOUR_VALUES = [4, 8, 16]


class LcpSettingsDialog(QDialog):
    """Pick cost function, neighbourhood and maximum slope for the interactive
    LCP tool."""

    def __init__(self, cost_key="tobler", neighbours=8, max_slope=None,
                 parent=None):
        super().__init__(parent)
        self.setWindowTitle("Interactive LCP settings")

        # Functions that need a formula have no input here; leave them out.
        self._keys = [k for k in cf.COST_FUNCTION_KEYS
                      if k not in cf.NEEDS_USER_INPUT]
        self.cost_combo = QComboBox()
        self.cost_combo.addItems(
            [cf.COST_FUNCTION_LABELS[cf.COST_FUNCTION_KEYS.index(k)]
             for k in self._keys])
        if cost_key in self._keys:
            self.cost_combo.setCurrentIndex(self._keys.index(cost_key))

        self.nb_combo = QComboBox()
        self.nb_combo.addItems([str(v) for v in NEIGHBOUR_VALUES])
        if neighbours in NEIGHBOUR_VALUES:
            self.nb_combo.setCurrentIndex(NEIGHBOUR_VALUES.index(neighbours))

        self.slope_spin = QDoubleSpinBox()
        self.slope_spin.setRange(0.0, 1000.0)
        self.slope_spin.setSuffix(" %")
        self.slope_spin.setSpecialValueText("no limit")   # shown at 0
        self.slope_spin.setValue(100.0 * (max_slope or 0.0))

        form = QFormLayout()
        form.addRow("Cost function", self.cost_combo)
        form.addRow("Neighbourhood", self.nb_combo)
        form.addRow("Maximum slope", self.slope_spin)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout()
        layout.addLayout(form)
        layout.addWidget(buttons)
        self.setLayout(layout)

    def selected_cost_key(self):
        return self._keys[self.cost_combo.currentIndex()]

    def selected_neighbours(self):
        return NEIGHBOUR_VALUES[self.nb_combo.currentIndex()]

    def selected_max_slope(self):
        """Maximum slope as rise/run, or None for no limit."""
        return self.slope_spin.value() / 100.0 or None
