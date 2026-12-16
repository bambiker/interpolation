"""Processing provider: the "CUTHI" group in the Processing Toolbox."""
import os

from qgis.core import QgsProcessingProvider
from qgis.PyQt.QtGui import QIcon

from .cuthi_algorithm import CuthiInterpolationAlgorithm


class CuthiProvider(QgsProcessingProvider):
    def loadAlgorithms(self):  # noqa: N802 (QGIS API name)
        self.addAlgorithm(CuthiInterpolationAlgorithm())

    def id(self):
        return "cuthi"

    def name(self):
        return "CUTHI"

    def icon(self):
        return QIcon(os.path.join(os.path.dirname(__file__), "icon.svg"))
