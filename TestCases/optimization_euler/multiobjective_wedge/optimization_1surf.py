"""Lift maximization and drag minimization on one surface of the wedge (continuous adjoint) with FADO.
Usage: python optimization_1surf.py CONFIG"""

import sys

from FADO import ScipyDriver
from fado_su2 import ShapeDesign

design = ShapeDesign(sys.argv[1], "continuous")
driver = ScipyDriver()
driver.addObjective("max", design.function("LIFT", "CL"), 1e-4)
driver.addObjective("min", design.function("DRAG", "CD"), 1.0)
design.optimize(driver)
