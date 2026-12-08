#!/usr/bin/env python
"""Write HiC-Pro's system configuration (<HiC-Pro folder>/config-system.txt).

HiC-Pro's scripts always read config-system.txt from the HiC-Pro folder. It is written at every run with the
folders of R, bowtie2, samtools and python of the active environment (found on PATH), so no path is stored in
the repository.

Usage: write_config_system.py <HiC-Pro folder>
"""

import os
import shutil
import sys

hicpro = os.path.abspath(sys.argv[1])

paths = {}
for key, tool in [("R_PATH", "R"), ("BOWTIE2_PATH", "bowtie2"), ("SAMTOOLS_PATH", "samtools"), ("PYTHON_PATH", "python")]:
    executable = shutil.which(tool)
    if executable is None:
        sys.exit("%s not found on PATH: activate the upstream environment" % tool)
    paths[key] = os.path.dirname(executable)

with open(os.path.join(hicpro, "config-system.txt"), "w") as nfile:
    nfile.write("#######################################################################\n")
    nfile.write("## HiC-Pro - System settings (written by script/write_config_system.py)\n")
    nfile.write("#######################################################################\n")
    for key, path in paths.items():
        nfile.write("%s = %s\n" % (key, path))
    nfile.write("INSTALL_PATH = %s\n" % hicpro)
    nfile.write("SCRIPTS = %s/scripts\n" % hicpro)
    nfile.write("SOURCES = %s/scripts/src\n" % hicpro)
    nfile.write("ANNOT_DIR = %s/annotation\n" % hicpro)
    nfile.write("CLUSTER_SCRIPT = %s/scripts/make_slurm_script.sh\n" % hicpro)
