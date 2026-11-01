"""Drag minimization of the NACA0012 (continuous adjoint) with FADO. Usage: python optimization.py CONFIG"""

import sys

from FADO import ScipyDriver
from fado_su2 import ShapeDesign

design = ShapeDesign(sys.argv[1], "continuous")
driver = ScipyDriver()
driver.addObjective("min", design.function("DRAG", "CD"), 0.001)
design.optimize(driver)
