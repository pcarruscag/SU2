"""Minimization of the time-averaged drag of the unsteady NACA0012, restarting the primal (discrete adjoint) with
FADO. Usage: python optimization.py CONFIG"""

import sys

from FADO import ScipyDriver
from fado_su2 import ShapeDesign

design = ShapeDesign(sys.argv[1], "discrete")
driver = ScipyDriver()
# Scaled by OPT_OBJECTIVE (1.0) times OPT_GRADIENT_FACTOR (0.1).
driver.addObjective("min", design.function("DRAG", "CD"), 0.1)
design.optimize(driver)
