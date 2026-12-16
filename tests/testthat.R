library(testthat)
library(Spectra)
library(MsBackendMzSpecLib)

test_file <- system.file("examples",
                         "fetal_brain_tiny_consensus_td.mzSpecLib.txt",
                         package = "MsBackendMzSpecLib")
be_test_file <- backendInitialize(MsBackendMzSpecLib(), test_file)

test_file_json <- system.file("examples",
                         "fetal_brain_tiny_consensus_td.mzSpecLib.json",
                         package = "MsBackendMzSpecLib")
be_test_file_json <- backendInitialize(MsBackendMzSpecLib(), test_file_json)

## Minimal file
small_lines <- c(
    "<mzSpecLib>",
    "MS:1003186|library format version=1.0",
    "MS:1003188|library name=mini",
    "[1]MS:1003207|library creation software=MS:1001477|SpectraST",
    "<AttributeSet Spectrum=all>",
    "MS:1000511|ms level=2",
    "<Spectrum=1>",
    "MS:1003061|library spectrum name=PEPTIDE/2",
    "[1]MS:1000894|retention time=1189.6",
    "[1]UO:0000000|unit=UO:0000010|second",
    "<Analyte=1>",
    "MS:1000888|stripped peptide sequence=PEPTIDE",
    "<Interpretation=1>",
    "MS:1003208|interpretation attribute=x",
    "<Peaks>",
    "100.1\t10\tb2",
    "200.2\t20\ty3",
    "<Spectrum=2>",
    "MS:1003061|library spectrum name=OTHER/3",
    "[1]MS:1000894|retention time=1175.3",
    "[1]UO:0000000|unit=UO:0000010|second",
    "<Peaks>",
    "300.3\t30\tb4"
)
small_file <- system.file("examples",
                         "small_file.mzSpecLib.txt",
                         package = "MsBackendMzSpecLib")
be <- backendInitialize(MsBackendMzSpecLib(), small_file)
small_file_json <- system.file("examples",
                         "small_file.mzSpecLib.json",
                         package = "MsBackendMzSpecLib")
be_json <- backendInitialize(MsBackendMzSpecLib(), small_file_json)

## Minimal file with optional columns
small_file_opt <- system.file("examples",
                         "small_file_opt.mzSpecLib.txt",
                         package = "MsBackendMzSpecLib")
small_file_opt_json <- system.file("examples",
                         "small_file_opt.mzSpecLib.json",
                         package = "MsBackendMzSpecLib")

test_check("MsBackendMzSpecLib")
