# Third-party data and attribution

Project code is licensed under the MIT License (see `LICENSE`).  That license
covers original code and repository-authored synthetic benchmark assets only;
it does **not** relicense third-party datasets or local-only restricted data.

## Publicly included third-party-derived parameters

- `src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json`:
  Al/Cu Ar+ and self-ion sputter-yield fit parameters `Y = a E^b` from
  Table 1 of J. T. Gudmundsson, *Physics and technology of magnetron sputtering
  discharges*, Plasma Sources Sci. Technol. 29 (2020) 113001,
  DOI 10.1088/1361-6595/abb7bd (open access, CC BY 4.0; Table 1 attributes the
  fits to Anders 2010).  Generic clean/contaminated metal Ar+ SEE reference
  values (0.07 / 0.16 at 400 eV) are cited from Section 7.5 of the same review
  (Phelps/Petrović fits) and are not Al/Cu surface-specific measurements.
  Attribution: © 2020 The Author(s), published by IOP Publishing Ltd, CC BY 4.0.

## Local-only datasets (not included in this repository)

The following real physical datasets are ingested locally under `data_local/`
(gitignored) after source/citation verification and are not redistributed:

- LXCat Puech Ar cross sections (`www.lxcat.net/Puech`; Puech & Torchin
  1986, J. Phys. D 19, 2309): LXCat terms forbid redistribution/commercial use.
- NIFS/IEEJ recommended Ar cross sections (IEEJ Technical Report #853, 2001;
  NIFS distribution): free public access with citation; redistribution requires
  review/permission.
- NIFS ALADDIN Ar I / Ar II / Al I / Cu I ionization evaluations
  (BELFAST / LOTZ): free public access with citation/acknowledgement;
  redistribution requires review/permission.

See `docs/data_provenance.md`, `docs/license_review.md` and
`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json` for URLs,
hashes and usage boundaries.  No raw restricted data are committed.
