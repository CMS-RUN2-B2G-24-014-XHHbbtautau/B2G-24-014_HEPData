#!/usr/bin/env python
"""
Entry point for the GitLab CI (.gitlab/build.sh runs `python write_yaml.py`).

Runs precious.py, the script that built the approved HEPData record of
B2G-24-014 (HEPData ins3112692, version 2), with the same options that were
used for it. Inputs are read from input/; the YAML files go to output/ and the
tarball to ./submission.tar.gz.
"""
import os
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)

cmd = [
    sys.executable, "precious.py",
    "--outdir", "output",
    "--shapes_dataset", "input/hepdata_input_hadd.root|PlotsBeforeFR_HepData_Dec_27_25/Run2",
    "--shapes_xunit", "GeV",
    "--postfit_rootfile", "input/hepdata_postfit_inputs_run2_1p6tev_combined.root",
    "--postfit_base", "PostFit/Run2/combined/shapes_fit_b",
    "--postfit_plot", "MX",
    "--postfit_x_title", "$M_{X}$",
    "--postfit_x_unit_in", "GeV",
    "--limits_spin0_json", "input/FullCLs_limits_forPaper_summary_TEV_spin_0.json",
    "--limits_spin2_json", "input/FullCLs_limits_forPaper_summary_TEV_spin_2.json",
    "--limits_x_title", "$m_{X}$",
    "--limits_x_unit", "TeV",
    "--limits_y_unit", "fb",
    "--pdfdir", "input/Images",
    "--attach_pdf_resource",
    "--remove_old",
]
print("Running:", " ".join(cmd))
sys.exit(subprocess.call(cmd))
