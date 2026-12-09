# Planet Nine archival imaging supplement

[Read the supplement and see the archival images](https://climatephysicsai.com/papers/planet-nine/imaging/).

| File | Contents |
| --- | --- |
| [measurements.csv](measurements.csv) | Usable exposures, UTC midpoints, model coordinates, fitted fluxes, local noise, original cutout URLs and SHA-256 hashes. Fluxes and noise are in microjanskys. |
| [exposures.json](exposures.json) | All requested cutouts, including archive errors. |
| [results.json](results.json) | Accepted and rejected exposures, same-filter stacks and ideal-point-source sensitivity estimates. |
| [orbit.py](orbit.py) | Geocentric propagation of the representative orbit from the 3 December study. |
| [scan.py](scan.py) | WCS registration, reference-star calibration, point-source photometry, alternating-date checks and nearby control measurements. |

Use Python 3.12 with NumPy 2.3.5, SciPy 1.17.0, Astropy 8.0.3 and Matplotlib. Run `python download.py` then `python scan.py` in this directory. Archive services can return transient errors. The download program reports hashes that differ from the recorded file bytes. The scan regenerates `results.json`, so run it in a working copy if you want to compare against the saved run.

Data came from the [MAST Pan-STARRS archive](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812239/How%2Bto%2Bretrieve%2Band%2Buse%2BPS1%2Bdata) and the [ZTF image service](https://doi.org/10.26131/IRSA539). Consult the source archives for full data credits.
