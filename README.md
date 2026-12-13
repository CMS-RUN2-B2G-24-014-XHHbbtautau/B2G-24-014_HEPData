# B2G-24-014 HEPData

Scripts and inputs behind the HEPData record of CMS B2G-24-014 ([ins3112692](https://www.hepdata.net/record/ins3112692), version 2). This repo mirrors [cms-b2g-hepdata/b2g-24-014](https://gitlab.cern.ch/cms-b2g-hepdata/b2g-24-014).

```
apptainer exec -B $PWD /cvmfs/unpacked.cern.ch/ghcr.io/hepdata/hepdata_lib:latest python write_yaml.py
```

`write_yaml.py` runs `precious.py` on the files in `input/`, using the options of the approved submission, and writes `output/` and `submission.tar.gz`. The original was built with hepdata_lib 0.20.0. A newer version changes only the "Created with" line.

- `submission_B2G_24_014_v4.tar.gz` is the approved tarball, byte-identical to HEPData v2.
- `input/*.root` come from [FinalStateHHbbtt](https://github.com/gparida/FinalStateHHbbtt) (`plotter/python/DataMCForCombineInputsForRun2_asymErr_alsoHepDataRootFiles.py`). The limit JSON files come from [XHHbbtt_StatisticalAnalysis](https://github.com/gparida/XHHbbtt_StatisticalAnalysis) (`lxplus_FullCLs/`).
- `old_scripts/` holds the earlier per-figure scripts, which `precious.py` replaced.
