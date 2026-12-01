# MsBackendMzSpecLib 0.97

## Changes in 0.97.6

- Refactor of `spectraData()` and `peaksData()` to improve performance.

## Changes in 0.97.5

- Add `parseVariables` parameter to `spectraVariables()` to get only the spectra
  variable in the file.
- Refactor output of `peaksData()` to align with Spectra.

## Changes in 0.97.4

- Add `extractByIndex()`, `"["`, `dataStorage` and `$`.
- Refactor the exporting methods.
- Add tests and docs.
- Add initial version of the vignette.

## Changes in 0.97.3

- Fix bug [#5](https://github.com/rformassspectrometry/MsBackendMzSpecLib/issues/5)

## Changes in 0.97.2

- Add Spectra methods: `spectraData()`, `peaksData()`, `peaksVariables()`,
  `spectraVariables()`
- Add tests and docs.

## Changes in 0.97.1

- Add base function to open MzSpecLib and indexing.

## Changes in 0.97.0

- Add mapping file between CV terms used in mzSpecLib and spectra variable
  names.
- Add functionality to translate between CV terms and spectra variable names.
