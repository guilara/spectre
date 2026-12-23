# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Legacy entry point for Visualization.Research.BeamContinuous."""

import sys
from importlib import import_module

if __name__ == "__main__":
    import runpy

    runpy.run_module(
        "spectre.Visualization.Research.BeamContinuous",
        run_name="__main__",
        alter_sys=True,
    )
else:
    sys.modules[__name__] = import_module(
        "spectre.Visualization.Research.BeamContinuous"
    )
