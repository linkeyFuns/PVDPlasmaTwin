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

- `src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json`:
  Cu target closure combining the Gudmundsson 2020 / Anders 2010 sputter-fit
  parameters above with experimental Ar+ ion-induced SEE anchor points for
  clean polycrystalline Cu extracted from the text of R. Buschhaus,
  M. Prenzel, A. von Keudell, *Plasma Sources Sci. Technol.* **31** (2022)
  025017, DOI 10.1088/1361-6595/ac4c4c (open access, CC BY 4.0):
  `gamma ≈ 0.04 ± 0.01` below 300 eV and clean Cu `gamma = 0.07` at 800 eV.
  Oxidized (0.2) and air-exposed (0.4) values at 800 eV are recorded only as
  sensitivity bounds, not defaults. The table uses coarse anchor-point linear
  interpolation/clamping, not a full digitized curve.
- `src/pvdplasmatwin/data/manifests/ar_al_cu_literature_hipims_benchmarks_v0.1.json`:
  repository-authored proxy benchmark configurations with DOI citations to
  Raadu et al. 2011 (DOI 10.1088/0963-0252/20/6/065007) and Gudmundsson et al.
  2022 (DOI 10.1016/j.surfcoat.2022.128189). No article text/figures are
  redistributed; abstract-reported conditions are separated from assumed proxy
  parameters. Marcak et al. 2015 (DOI 10.1063/1.4932309) is cited as a blocked
  Al SEE source and no values are included.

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
- OPEN-ADAS ADF04 Al I (`ic#al0.dat`, adf04/cophps#al/dw) and Cu I
  (`ls#cu0.dat`, adf04/copmm#29): downloaded from https://open.adas.ac.uk/
  under OPEN-ADAS Terms & Conditions (personal research use only; no
  commercial use, redistribution or incorporation into code/system without
  prior written permission from the ADAS Project). Raw files and derived full
  excitation tables remain local-only under `data_local/sources/open_adas_al_cu_20261231/`
  and are not committed or redistributed. The public repository contains only
  the parser, metadata/hashes and local-only ingestion code.

See `docs/data_provenance.md`, `docs/license_review.md` and
`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json` for URLs,
hashes and usage boundaries.  No raw restricted data are committed.
