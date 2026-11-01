"""Shape design problems for FADO. The variables of DEFINITION_DV deform the mesh (SU2_DEF), the primal and adjoint
runs are done by adjoint_gradient.sh, configs are modified with the helpers of common.sh."""

import os
import subprocess

import scipy.optimize
from FADO import (ExternalRun, Function, InputVariable, LabeledTableReader, PreStringHandler, TableReader)

WORKFLOWS = os.path.dirname(os.path.abspath(__file__))


def shell(function, *args):
    """Output of a function of common.sh."""
    script = f'source "{WORKFLOWS}/common.sh"; {function} "$@"'
    return subprocess.run(["bash", "-c", script, "bash", *args], check=True, capture_output=True, text=True).stdout.strip()


class ShapeDesign:
    """Variables, mesh deformation and primal run of CONFIG, method is "discrete" or "continuous" (adjoint)."""

    def __init__(self, config, method):
        self.config = config
        self.method = method
        self.ext = shell("tab_ext", config)

        # SU2_DEF needs the variables as DV_KIND, DV_PARAM, etc., FADO writes their values to DV_VALUE.
        dvs = shell("dv_options", config, "0").split("\n")
        shell("cfg", config, "config_DEF.cfg", *dvs, "MESH_OUT_FILENAME=mesh_out.su2")
        size = len(dvs[0].split(","))
        lower = float(shell("opt", config, "OPT_BOUND_LOWER") or -1e10)
        upper = float(shell("opt", config, "OPT_BOUND_UPPER") or 1e10)
        self.variables = InputVariable(0.0, PreStringHandler("DV_VALUE="), size, 1.0, lower, upper)

        mesh = shell("opt", config, "MESH_FILENAME")
        # The initial design (all values 0) is the original mesh.
        deform = ExternalRun("DEFORM", f"grep -q '^DV_VALUE=.*[1-9]' config_DEF.cfg && SU2_DEF config_DEF.cfg || cp {mesh} mesh_out.su2")
        deform.addConfig("config_DEF.cfg")
        deform.addData(mesh)
        deform.addExpected("mesh_out.su2")

        # The other files of the case (solutions to restart from, zone configs, etc.).
        primal = ExternalRun("DIRECT", f"adjoint_gradient.sh {method} --primal-only {config}")
        primal.addConfig(config)
        primal.addData("DEFORM/mesh_out.su2", destination=mesh)
        for file in sorted(os.listdir(".")):
            if os.path.isfile(file) and file not in (config, mesh, "config_DEF.cfg") and not file.endswith(".log"):
                primal.addData(file)
        self.steps = [deform, primal]

        # The history of the primal, time averages for unsteady problems.
        self.history = shell("opt", config, "CONV_FILENAME") or "history"
        self.unsteady = shell("opt", config, "TIME_DOMAIN") == "YES"
        if self.unsteady and shell("opt", config, "RESTART_SOL") == "YES":
            self.history += "_%05d" % int(shell("opt", config, "RESTART_ITER"))
        self.history += "." + self.ext

    def function(self, objective, column):
        """Function OBJECTIVE (an SU2 OBJECTIVE_FUNCTION) read from COLUMN of the history, its gradient is computed
        by an adjoint run in the directory of the primal (FADO creates a new directory for each run)."""
        column = f"tavg[{column}]" if self.unsteady else column
        function = Function(objective, f"DIRECT/{self.history}", LabeledTableReader(f'"{column}"'))
        config = f"config_{objective}.cfg"
        shell("cfg", self.config, config, f"OBJECTIVE_FUNCTION={objective}", "OBJECTIVE_WEIGHT=1.0")
        for step in self.steps:
            function.addValueEvalStep(step)
        self.steps[1].addConfig(config)

        adjoint = ExternalRun(f"ADJOINT_{objective}", f"cd ../DIRECT && adjoint_gradient.sh {self.method} --adjoint-only {config}")
        gradient = f"of_grad_{shell('adj_suffix', config)}.{self.ext}"
        adjoint.addExpected(f"../DIRECT/{gradient}")
        function.addGradientEvalStep(adjoint)
        function.addInputVariable(self.variables, f"DIRECT/{gradient}", TableReader(None, 1, (1, 0), delim=","))
        return function

    def optimize(self, driver):
        """SLSQP for OPT_ITERATIONS, printing the log of the iterations."""
        driver.preprocess()
        options = {"maxiter": int(shell("opt", self.config, "OPT_ITERATIONS") or 100), "iprint": 2, "disp": True}
        return scipy.optimize.minimize(driver.fun, driver.getInitial(), method="SLSQP", jac=driver.grad,
                                       bounds=driver.getBounds(), constraints=driver.getConstraints(), options=options)
