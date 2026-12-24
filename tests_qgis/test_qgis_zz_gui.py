# -*- coding: utf-8 -*-
"""Map tool, settings dialog and unloading. Runs last: it unloads the plugin."""

import numpy as np
import pytest
from conftest import X0, Y0
from qgis.core import (
    QgsApplication, QgsCoordinateReferenceSystem, QgsCoordinateTransform,
    QgsPointXY, QgsProject,
)
from qgis.gui import QgsMapMouseEvent
from qgis.PyQt.QtCore import QEvent, QPoint, Qt, QTimer
from qgis.PyQt.QtWidgets import QDialog, QDialogButtonBox

START, END = (100, 100), (1700, 1700)


@pytest.fixture(scope="module")
def messages():
    """Message boxes the map tool would show, as (kind, text)."""
    return []


@pytest.fixture(scope="module")
def tool(plugin, messages):
    import itinera.gui.point_pick_tool as module

    class Boxes:
        @staticmethod
        def warning(_parent, _title, text):
            messages.append(("warning", text))

        @staticmethod
        def critical(_parent, _title, text):
            messages.append(("critical", text))

        @staticmethod
        def information(_parent, _title, text):
            messages.append(("information", text))

    module.QMessageBox = Boxes
    plugin.action.trigger()
    return plugin.map_tool


def show(world, iface, app, crs):
    canvas = iface.canvas
    canvas.resize(600, 600)
    canvas.setDestinationCrs(crs)
    canvas.setLayers([world.dem])
    canvas.setExtent(QgsCoordinateTransform(
        world.crs, crs, QgsProject.instance()).transformBoundingBox(
            world.dem.extent()))
    canvas.show()
    app.processEvents()


def click(world, iface, place):
    canvas = iface.canvas
    to_canvas = QgsCoordinateTransform(
        world.crs, canvas.mapSettings().destinationCrs(), QgsProject.instance())
    at = canvas.mapSettings().mapToPixel().transform(
        to_canvas.transform(QgsPointXY(X0 + place[0], Y0 - place[1])))
    canvas.mapTool().canvasReleaseEvent(QgsMapMouseEvent(
        canvas, QEvent.Type.MouseButtonRelease, QPoint(int(at.x()), int(at.y())),
        Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier))


def draw(world, iface):
    """Two clicks; the cost named by the one new path layer."""
    before = set(QgsProject.instance().mapLayers())
    click(world, iface, START)
    click(world, iface, END)
    [new] = set(QgsProject.instance().mapLayers()) - before
    layer = QgsProject.instance().mapLayer(new)
    assert layer.crs().authid() == "EPSG:32637" and layer.featureCount() == 1
    return float(layer.name().split()[-1].rstrip(")"))


def lcp_cost(world, **parameters):
    [row] = world.run("leastcostpath", DEM=world.dem, ORIGIN=world.origin,
                      DEST=world.dest, OUTPUT="memory:", **parameters).rows()
    return row["cost"]


def test_wrong_layer_is_reported(world, iface, app, tool, messages):
    show(world, iface, app, world.crs)
    assert iface.canvas.mapTool() is tool
    for layer in (None, world.origin):
        iface.layer = layer
        click(world, iface, START)
        assert messages.pop() == ("warning", "Select a DEM raster layer first.")


def test_two_clicks_draw_the_path(world, iface, app, tool, messages):
    show(world, iface, app, world.crs)
    iface.layer = world.dem
    # A click hits the neighbouring cell at most.
    assert draw(world, iface) == pytest.approx(lcp_cost(world), rel=0.05)
    assert tool.rubber.numberOfVertices() > 10 and not messages


def answer(iface, button, **values):
    """Answer the settings dialog once it is open; returns what it showed."""
    shown = []

    def act():
        [dialog] = [w for w in iface.window.findChildren(QDialog) if w.isVisible()]
        shown.append((dialog.selected_cost_key(), dialog.selected_neighbours(),
                      dialog.selected_max_slope()))
        dialog.cost_combo.setCurrentIndex(dialog._keys.index("pandolf"))
        dialog.nb_combo.setCurrentIndex(2)
        dialog.slope_spin.setValue(12.5)
        dialog.findChild(QDialogButtonBox).button(button).click()

    QTimer.singleShot(300, act)
    return shown


def test_settings_dialog(world, iface, app, plugin, tool, messages):
    def settings():
        return tool.cost_key, tool.neighbours, tool.max_slope

    buttons = QDialogButtonBox.StandardButton
    default, chosen = ("tobler", 8, None), ("pandolf", 16, 0.125)
    for button, after in ((buttons.Cancel, default), (buttons.Ok, chosen)):
        shown = answer(iface, button)
        plugin.settings_action.trigger()
        assert shown == [default] and settings() == after
    shown = answer(iface, buttons.Cancel)    # opens with the values chosen
    plugin.settings_action.trigger()
    assert shown == [chosen]

    # The settings hold for the next path, here on a canvas in degrees.
    show(world, iface, app, QgsCoordinateReferenceSystem("EPSG:4326"))
    iface.layer = world.dem
    limited = draw(world, iface)
    drawn = tool.rubber.asGeometry().boundingBox()       # degrees, on the canvas
    assert 38 < drawn.xMinimum() < drawn.xMaximum() < 40
    assert 31 < drawn.yMinimum() < drawn.yMaximum() < 32
    assert limited == pytest.approx(
        lcp_cost(world, COST_FN=7, NEIGHBOURS=2, MAX_SLOPE=12.5), rel=0.05)
    tool.set_settings("pandolf", 16, None)   # must rebuild the graph
    assert draw(world, iface) < limited and not messages


def test_geographic_dem_is_reported(world, iface, tool, messages):
    iface.layer = world.raster(np.full((20, 20), 5.0), epsg=4326,
                               transform=(36.0, 0.001, 0.0, 32.0, 0.0, -0.001))
    click(world, iface, START)
    click(world, iface, END)
    assert messages.pop()[0] == "critical"


def test_unload(plugin, iface, tool):
    plugin.action.trigger()
    assert iface.canvas.mapTool() is not tool
    plugin.unload()
    assert QgsApplication.processingRegistry().providerById("itinera") is None
    assert not iface.icons and not iface.menu
