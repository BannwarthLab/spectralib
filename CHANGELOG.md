# [1.2.0]

- `browse_dataset`: enable uploading `.csv` files to compare against spectra from dataset in the local build of browse.

# [1.1.3]

- `load_dataset_metadata` keeps casing of `mol`, `doi`, and does not return only lower case.
- `load_dataset_metadata` returns canonical solvent names (e.g. `toluene` for `tol`) to fix `count_solvents`, `get_solvents` and `filter_records` per solvent.
- `get_solvents_by_molecule` returns a sorted list of solvents for each system.
- `read_spectrum` rejects `nan` and `inf` in header and data, wavelengths <= 0, and file names without `LUM` or `CPL`.

# [1.1.2]

- Add test that number of electrons minus charge (`.CHRG`) minus `.UHF` must be even.
- Move `TRUNCATED` to `spectralib.dataset`. Browse page marks truncated structures.
- Fix spectrum files to LF. Add `.gitattributes` to keep LF in `data/`.

# [1.1.1]

- Small fix in static `browse/` page.
- Limit `requires-python` to `>=3.12,<3.15` as in `environment.yml`. Fix link checks with `doi.org`.

# [1.1.0]

- Add `browse_dataset` to view molecules in dataset. A static copy is published next to the documentation, under `browse/`.
- Fix geometry and fingerprints of molecule 23. Update MolBar for system 17. 
- Update structures to optimization with GFN2-xTB and xtb version 6.8.0. 

# [1.0.1]

- Update CI/CD pipeline to use [tcgm-cicd](https://gitlab.git.nrw/rwth-bannwarthlab/utils/tcgm-cicd). 
- Update reference of mol. 38 in .bib file. 

# [1.0.0] 
Initial release.

- 52 entries with LUM and CPL data from literature. 