#!/usr/bin/env python3
"""Build the SPH renderer and make a gas and stellar density movie."""

import os
import subprocess
import sys

from render_galaxy_movie import ROOT, parse_args, render_movie


if __name__ == "__main__":
    try:
        args = parse_args(sph=True)
        binary = args.binary.relative_to(ROOT)
        # Config.mk appends the project's build options to OPT.
        env = os.environ.copy()
        env["OPT"] = (env.get("OPT", "") +
                      " -DKERNEL_SMOOTHING -DSPH_EXACT_KNN -DMAX_H_SKIP_PX=1000000")
        subprocess.run(["make", "-s", f"BIN={binary}", f"BUILD_DIR={binary.parent}", "all"],
                       cwd=ROOT, env=env, check=True)
        render_movie(args, sph=True)
    except (OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
