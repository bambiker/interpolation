"""CUTHI interpolation - QGIS plugin entry point."""


def classFactory(iface):  # noqa: N802 (QGIS API name)
    from .cuthi_plugin import CuthiPlugin
    return CuthiPlugin(iface)
