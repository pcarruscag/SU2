"""Drag minimization over two surfaces of the wedge (continuous adjoint) with FADO.
Usage: python optimization_2surf.py CONFIG"""

import sys

from FADO import ScipyDriver
from fado_su2 import ShapeDesign

design = ShapeDesign(sys.argv[1], "continuous")
driver = ScipyDriver()
driver.addObjective("min", design.function("DRAG", "CD"), 1.0)
design.optimize(driver)
