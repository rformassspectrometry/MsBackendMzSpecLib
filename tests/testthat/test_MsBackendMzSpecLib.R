test_that("spectraVariableMapping,MsBackendMzSpecLib works", {
    res <- spectraVariableMapping(MsBackendMzSpecLib())
    expect_true(is.character(res))
    expect_equal(res, MsBackendMzSpecLib:::.SV2CV)
})

test_that("spectraVariables,MsBackendMzSpecLib works", {
    ## txt
    sv <- spectraVariables(be, BPPARAM = BiocParallel::SerialParam())
    expect_equal(length(sv), 20)
    expect_true(all(c("msLevel", "scanIndex", "mz", "intensity",
                        "dataStorage", "dataOrigin", "library_spectrum_name")
                    %in% sv))

    tmp <- be
    tmp$other_var <- "b"
    expect_true("other_var" %in% spectraVariables(tmp,
                                BPPARAM = BiocParallel::SerialParam()))

    ## json
    sv_json <- spectraVariables(be_json, BPPARAM = BiocParallel::SerialParam())
    expect_equal(length(sv_json), 21)
    expect_true(all(c("msLevel", "scanIndex", "mz", "intensity",
                        "dataStorage", "dataOrigin", "library_spectrum_name")
                    %in% sv_json))

    tmp_json <- be_json
    tmp_json$other_var <- "b"
    expect_true("other_var" %in% spectraVariables(tmp_json,
                                BPPARAM = BiocParallel::SerialParam()))
})

test_that("validity of MsBackendMzSpecLib works", {
    expect_true(validObject(MsBackendMzSpecLib()))
    expect_true(validObject(be))
    expect_true(validObject(be_json))

    bad <- be
    bad@index$file[] <- 99L
    expect_error(validObject(bad), "must point into")

    bad <- be
    bad@fileNames <- character()
    expect_error(validObject(bad), "must point into")
})

test_that("backendInitialize,MsBackendMzSpecLib works", {
    expect_error(backendInitialize(MsBackendMzSpecLib()),
                    "'files' is mandatory")
    expect_error(backendInitialize(MsBackendMzSpecLib(), 1),
                "'files' is expected to be a character vector")
    expect_error(backendInitialize(MsBackendMzSpecLib(),
                                   file.path(tempdir(), "does_not_exist.txt")),
                "not found")

    ## empty files: returns object unchanged
    be_empty <- backendInitialize(MsBackendMzSpecLib(), character())
    expect_equal(MsBackendMzSpecLib(), be_empty)

    ## TXT
    ## Small example
    be_small <- backendInitialize(MsBackendMzSpecLib(), small_file)
    expect_s4_class(be_small, "MsBackendMzSpecLib")
    expect_true(validObject(be_small))
    expect_equal(be_small@fileNames, normalizePath(small_file))
    expect_equal(nrow(be_small@index), 4L)
    expect_true(all(be_small@index$file == 1L))
    expect_equal(nrow(be_small@header), 3L)

    ## multiple files
    be_files <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file, test_file))
    expect_equal(length(be_files@fileNames), 2L)
    expect_equal(sort(unique(be_files@index$file)), 1:2)
    expect_equal(nrow(be_files@index), 18L)

    ## JSON
    ## Small example
    be_small_json <- backendInitialize(MsBackendMzSpecLib(), small_file_json)
    expect_s4_class(be_small_json, "MsBackendMzSpecLib")
    expect_true(validObject(be_small_json))
    expect_equal(be_small_json@fileNames, normalizePath(small_file_json))
    expect_equal(nrow(be_small_json@index), 2L)
    expect_true(all(be_small_json@index$file == 1L))
    expect_equal(nrow(be_small_json@header), 3L)

    ## multiple files
    be_files_json <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file_json, test_file_json))
    expect_equal(length(be_files_json@fileNames), 2L)
    expect_equal(sort(unique(be_files_json@index$file)), 1:2)
    expect_equal(nrow(be_files_json@index), 12L)
})

test_that("show,MsBackendMzSpecLib works", {
    expect_output(show(be), "MsBackendMzSpecLib with 2 spectra")
    expect_output(show(be), "library format version:")
    expect_output(show(be), "1.0", fixed = TRUE)
    expect_output(show(be), "files:")
    expect_output(show(be), basename(small_file), fixed = TRUE)

    expect_output(show(be_json), "MsBackendMzSpecLib with 2 spectra")
    expect_output(show(be_json), "library format version:")
    expect_output(show(be_json), "1.0", fixed = TRUE)
    expect_output(show(be_json), "files:")
    expect_output(show(be_json), basename(small_file_json), fixed = TRUE)

    ## empty backend
    expect_output(show(MsBackendMzSpecLib()), "with 0 spectra")
})

test_that("length,MsBackendMzSpecLib works", {
    expect_equal(length(MsBackendMzSpecLib()), 0L)
    expect_equal(length(be), 2L)
    expect_equal(length(be_json), 2L)
})

test_that("spectraData,MsBackendMzSpecLib works txt", {
    sd <- spectraData(be, BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd), 2L)
    expect_equal(sd$scanIndex, 1:2)
    expect_equal(sd$msLevel, c(2L, 2L))
    expect_equal(sd$dataOrigin, rep(basename(be@fileNames), 2))
    expect_equal(sd$dataStorage, rep(be@fileNames, 2))
    expect_equal(sd$library_spectrum_name, c("PEPTIDE/2", "OTHER/3"))

    ## subset of columns
    sd2 <- spectraData(be, c("scanIndex", "msLevel"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd2), c("scanIndex", "msLevel"))
    expect_equal(nrow(sd2), 2L)

    ## unknown columns return an error
    expect_error(spectraData(be, c("scanIndex", "not_a_variable"),
                        BPPARAM = BiocParallel::SerialParam()),
                "not available.")

    ## peaks columns
    sd4 <- spectraData(be, c("scanIndex", "mz", "intensity"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd4), c("scanIndex", "mz", "intensity"))
    expect_equal(sd4$mz[[1]], c(100.1, 200.2))
    expect_equal(sd4$mz[[2]], 300.3)
    expect_equal(sd4$intensity[[1]], c(10, 20))
    expect_equal(sd4$intensity[[2]], 30)
    sd5 <- spectraData(be, c("scanIndex", "mz"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd5), c("scanIndex", "mz"))

    ## multiple files
    be_files <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file, small_file))
    sd6 <- spectraData(be_files, c("scanIndex", "dataOrigin", "dataStorage"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd6), 4L)
    expect_equal(sd6$scanIndex, c(1:2, 1:2))
    expect_equal(sd6$dataOrigin,
                 rep(basename(be_files@fileNames), each = 2))

    ## Read real file
    sd_test_file <- spectraData(be_test_file, c("scanIndex", "msLevel"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd_test_file), c("scanIndex", "msLevel"))
    expect_equal(nrow(sd_test_file), 10L)

    ## Add variables
    tmp <- be
    tmp$other_var <- "b"
    sd7 <- spectraData(tmp, BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd7), 2L)
    expect_equal(sd7$other_var, c("b", "b"))
    expect_equal(sd7$library_spectrum_name, c("PEPTIDE/2", "OTHER/3"))
})

test_that("spectraData,MsBackendMzSpecLib works json", {
    sd_json <- spectraData(be_json, BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd_json), 2L)
    expect_equal(sd_json$scanIndex, 1:2)
    expect_equal(sd_json$msLevel, c(2L, 2L))
    expect_equal(sd_json$dataOrigin, rep(basename(be_json@fileNames), 2))
    expect_equal(sd_json$dataStorage, rep(be_json@fileNames, 2))
    expect_equal(sd_json$library_spectrum_name, c("PEPTIDE/2", "OTHER/3"))

    ## subset of columns
    sd2_json <- spectraData(be_json, c("scanIndex", "msLevel"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd2_json), c("scanIndex", "msLevel"))
    expect_equal(nrow(sd2_json), 2L)

    ## unknown columns return an error
    expect_error(spectraData(be_json, c("scanIndex", "not_a_variable"),
                        BPPARAM = BiocParallel::SerialParam()),
                "not available.")

    ## peaks columns
    sd4_json <- spectraData(be_json, c("scanIndex", "mz", "intensity"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd4_json), c("scanIndex", "mz", "intensity"))
    expect_equal(sd4_json$mz[[1]], c(100.1, 200.2))
    expect_equal(sd4_json$mz[[2]], 300.3)
    expect_equal(sd4_json$intensity[[1]], c(10, 20))
    expect_equal(sd4_json$intensity[[2]], 30)
    sd5_json <- spectraData(be_json, c("scanIndex", "mz"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd5_json), c("scanIndex", "mz"))

    ## multiple files
    be_files_json <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file_json, small_file_json))
    sd6_json <- spectraData(be_files_json,
                        c("scanIndex", "dataOrigin", "dataStorage"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd6_json), 4L)
    expect_equal(sd6_json$scanIndex, c(1:2, 1:2))
    expect_equal(sd6_json$dataOrigin,
                 rep(basename(be_files_json@fileNames), each = 2))

    ## Read real file
    sd_test_file_json <- spectraData(be_test_file_json,
                        c("scanIndex", "msLevel"),
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(sd_test_file_json), c("scanIndex", "msLevel"))
    expect_equal(nrow(sd_test_file_json), 10L)

    ## Add variables
    tmp_json <- be_json
    tmp_json$other_var <- "b"
    sd7_json <- spectraData(tmp_json, BPPARAM = BiocParallel::SerialParam())
    expect_equal(nrow(sd7_json), 2L)
    expect_equal(sd7_json$other_var, c("b", "b"))
    expect_equal(sd7_json$library_spectrum_name, c("PEPTIDE/2", "OTHER/3"))
})

test_that("peaksData,MsBackendMzSpecLib works txt", {
    pd <- peaksData(be, BPPARAM = BiocParallel::SerialParam())
    ## one element per file, each with one element per spectrum
    expect_type(pd, "list")
    expect_length(pd, 2L)
    expect_length(pd[[1]], 2L)
    p1 <- pd[[1]]
    p2 <- pd[[2]]
    expect_equal(colnames(p1), c("mz", "intensity"))
    expect_equal(p1$mz, c(100.1, 200.2))
    expect_equal(p1$intensity, c(10, 20))
    expect_equal(p2$mz, 300.3)
    expect_equal(p2$intensity, 30)

    ## subset of columns
    pd2 <- peaksData(be, columns = "mz", BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(pd2[[1]]), "mz")
    expect_equal(colnames(pd2[[2]]), "mz")

    ## unavailable column
    expect_error(peaksData(be, columns = c("mz", "not_a_column"),
                        BPPARAM = BiocParallel::SerialParam()),
                 "not available")

    ## File with optional columns
    be_test <- backendInitialize(MsBackendMzSpecLib(), small_file_opt)
    pd3 <- peaksData(be_test,
                    c("mz", "intensity", "annotation", "optional_col"),
                    BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(pd3[[1]]),
                    c("mz", "intensity", "annotation", "optional_col"))
    expect_equal(colnames(pd3[[2]]),
                    c("mz", "intensity", "annotation"))
    expect_equal(pd3[[1]]$optional_col, c(1, 2))

    ## Read real file
    pd_test_file <- peaksData(be_test_file,
                              BPPARAM = BiocParallel::SerialParam())
    expect_type(pd_test_file, "list")
    expect_length(pd_test_file, 10L)

    ## multiple files
    be_files <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file, small_file))
    pd_multiple_files <- peaksData(be_files)
    expect_type(pd_multiple_files, "list")
    expect_length(pd_multiple_files, 4L)
    expect_equal(colnames(pd_multiple_files[[1]]), c("mz", "intensity"))
    expect_equal(pd_multiple_files[[1]], pd_multiple_files[[3]])
})

test_that("peaksData,MsBackendMzSpecLib works json", {
    pd_json <- peaksData(be_json, BPPARAM = BiocParallel::SerialParam())
    ## one element per file, each with one element per spectrum
    expect_type(pd_json, "list")
    expect_length(pd_json, 2L)
    expect_length(pd_json[[1]], 2L)
    p1 <- pd_json[[1]]
    p2 <- pd_json[[2]]
    expect_equal(colnames(p1), c("mz", "intensity"))
    expect_equal(p1$mz, c(100.1, 200.2))
    expect_equal(p1$intensity, c(10, 20))
    expect_equal(p2$mz, 300.3)
    expect_equal(p2$intensity, 30)

    ## subset of columns
    pd2_json <- peaksData(be_json, columns = "mz",
                        BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(pd2_json[[1]]), "mz")
    expect_equal(colnames(pd2_json[[2]]), "mz")

    ## unavailable column
    expect_error(peaksData(be_json, columns = c("mz", "not_a_column"),
                        BPPARAM = BiocParallel::SerialParam()),
                 "not available")

    ## File with optional columns
    be_test_json <- backendInitialize(MsBackendMzSpecLib(), small_file_opt_json)
    pd3_json <- peaksData(be_test_json,
                    c("mz", "intensity", "annotation", "optional_col"),
                    BPPARAM = BiocParallel::SerialParam())
    expect_equal(colnames(pd3_json[[1]]),
                    c("mz", "intensity", "annotation", "optional_col"))
    expect_equal(colnames(pd3_json[[2]]),
                    c("mz", "intensity", "annotation"))
    expect_equal(pd3_json[[1]]$optional_col, c(1, 2))

    ## Read real file
    pd_test_file_json <- peaksData(be_test_file_json,
                              BPPARAM = BiocParallel::SerialParam())
    expect_type(pd_test_file_json, "list")
    expect_length(pd_test_file_json, 10L)

    ## multiple files
    be_files_json <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file_json, small_file_json))
    pd_multiple_files_json <- peaksData(be_files_json)
    expect_type(pd_multiple_files_json, "list")
    expect_length(pd_multiple_files_json, 4L)
    expect_equal(colnames(pd_multiple_files_json[[1]]), c("mz", "intensity"))
    expect_equal(pd_multiple_files_json[[1]], pd_multiple_files_json[[3]])
})

test_that("peaksVariables,MsBackendMzSpecLib works", {
    ## TXT
    pv <- peaksVariables(be, BPPARAM = BiocParallel::SerialParam())
    expect_type(pv, "character")
    expect_equal(pv, c("mz", "intensity", "annotation"))

    be_test <- backendInitialize(MsBackendMzSpecLib(), small_file_opt)
    expect_equal(peaksVariables(be_test, index = 1L,
                                BPPARAM = BiocParallel::SerialParam()),
                c("mz", "intensity", "annotation", "optional_col"))
    expect_equal(peaksVariables(be_test, index = 2L,
                                BPPARAM = BiocParallel::SerialParam()),
                c("mz", "intensity", "annotation"))

    ## JSON
    pv_json <- peaksVariables(be_json, BPPARAM = BiocParallel::SerialParam())
    expect_type(pv_json, "character")
    expect_equal(pv_json, c("mz", "intensity", "annotation"))

    be_test_json <- backendInitialize(MsBackendMzSpecLib(), small_file_opt_json)
    expect_equal(peaksVariables(be_test_json, index = 1L,
                                BPPARAM = BiocParallel::SerialParam()),
                c("mz", "intensity", "annotation", "optional_col"))
    expect_equal(peaksVariables(be_test_json, index = 2L,
                                BPPARAM = BiocParallel::SerialParam()),
                c("mz", "intensity", "annotation"))
})

test_that("[,MsBackendMzSpecLib works txt", {
    expect_error(MsBackendMzSpecLib()[1])

    res <- be[1]
    expect_true(validObject(res))
    expect_equal(res@index, be@index[1:3, , drop = FALSE])
    expect_equal(res@index$tag, c("<mzSpecLib>", "<AttributeSet Spectrum=all>",
                                    "<Spectrum=1>" ))

    res <- be[c(TRUE, rep(FALSE, length(be) - 1))]
    expect_true(validObject(res))
    expect_equal(res@index, be@index[1:3, , drop = FALSE])
    expect_equal(res@index$tag, c("<mzSpecLib>", "<AttributeSet Spectrum=all>",
                                    "<Spectrum=1>" ))

    res <- be_test_file[c(10, 1, 4)]
    expect_true(validObject(res))
    expect_equal(res@index,
                be_test_file@index[c(1:4, 14, 5, 8), , drop = FALSE])
    expect_all_equal(res@index$file, 1L)
    expect_equal(rtime(res), rtime(be_test_file)[c(10, 1, 4)])

    ## arbitrary order with duplication
    res <- be_test_file[c(10, 4, 1, 6, 1, 4)]
    expect_true(validObject(res))
    expect_equal(res@index, be_test_file@index[c(1:4, 14, 8, 5, 10, 5, 8), ])
    expect_all_equal(res@index$file, 1L)
    expect_equal(rtime(res), rtime(be_test_file)[c(10, 4, 1, 6, 1, 4)])

    res <- be[]
    expect_equal(length(res), length(be))

    ## multiple files
    be_files <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file, small_file_opt))
    res <- be_files[c(2,3)]
    expect_equal(unique(res@index$file), c(1,2))
    sps_res <- spectraData(res)
    expect_false(sps_res$dataOrigin[1] == sps_res$dataOrigin[2])
    expect_false(sps_res$dataStorage[1] == sps_res$dataStorage[2])

    expect_error(be[10^7], "index out of bounds")
})

test_that("[,MsBackendMzSpecLib works json", {
    expect_error(MsBackendMzSpecLib()[1])

    res_json <- be_json[1]
    expect_true(validObject(res_json))
    expect_equal(res_json@index, be_json@index[1, , drop = FALSE])
    expect_equal(res_json@index$key, 1L)

    res_json <- be_json[c(TRUE, rep(FALSE, length(be_json) - 1))]
    expect_true(validObject(res_json))
    expect_equal(res_json@index, be_json@index[1, , drop = FALSE])
    expect_equal(res_json@index$key, 1L)

    res_json <- be_test_file_json[c(10, 1, 4)]
    expect_true(validObject(res_json))
    expect_equal(res_json@index,
                be_test_file_json@index[c(10, 1, 4), , drop = FALSE])
    expect_all_equal(res_json@index$file, 1L)
    expect_equal(rtime(res_json), rtime(be_test_file_json)[c(10, 1, 4)])

    ## arbitrary order with duplication
    res_json <- be_test_file_json[c(10, 4, 1, 6, 1, 4)]
    expect_true(validObject(res_json))
    expect_equal(res_json@index,
                be_test_file_json@index[c(10, 4, 1, 6, 1, 4), ])
    expect_all_equal(res_json@index$file, 1L)
    expect_equal(rtime(res_json),
                rtime(be_test_file_json)[c(10, 4, 1, 6, 1, 4)])

    res_json <- be_json[]
    expect_equal(length(res_json), length(be_json))

    ## multiple files
    be_files_json <- backendInitialize(MsBackendMzSpecLib(),
                                    c(small_file_json, small_file_opt_json))
    res_json <- be_files_json[c(2,3)]
    expect_equal(unique(res_json@index$file), c(1,2))
    sps_res_json <- spectraData(res_json)
    expect_false(sps_res_json$dataOrigin[1] == sps_res_json$dataOrigin[2])
    expect_false(sps_res_json$dataStorage[1] == sps_res_json$dataStorage[2])

    expect_error(be_json[10^7], "index out of bounds")
})

test_that("dataStorage,MsBackendMzSpecLib works", {
    expect_equal(dataStorage(MsBackendMzSpecLib()), character(0))

    ## TXT
    res <- dataStorage(be)
    expect_equal(length(res), length(be))
    expect_equal(res,
            be@fileNames[be@index[grep("^<Spectrum", be@index$tag), "file"]])

    expect_equal(basename(dataStorage(be)), dataOrigin(be))

    res <- spectraData(be, "dataStorage")[, 1L]
    expect_equal(length(res), length(be))
    expect_equal(res,
            be@fileNames[be@index[grep("^<Spectrum", be@index$tag), "file"]])

    ## JSON
    res_json <- dataStorage(be_json)
    expect_equal(length(res_json), length(be_json))
    expect_equal(res_json, be_json@fileNames[be_json@index[, "file"]])

    expect_equal(basename(dataStorage(be_json)), dataOrigin(be_json))

    res_json <- spectraData(be_json, "dataStorage")[, 1L]
    expect_equal(length(res_json), length(be_json))
    expect_equal(res_json, be_json@fileNames[be_json@index[, "file"]])
})

test_that("$,MsBackendMzSpecLib works", {
    ## TXT
    res_all <- spectraData(be)

    res <- be$mz
    expect_equal(res, res_all$mz)

    expect_equal(be$dataOrigin, dataOrigin(be))
    expect_equal(be$dataStorage, dataStorage(be))

    res <- spectraData(be)
    expect_equal(res$scanIndex, be$scanIndex)
    expect_equal(res$library_spectrum_name, be$library_spectrum_name)

    expect_error(be$not_exist, "not available")

    ## JSON
    res_all_json <- spectraData(be_json)

    res_json <- be_json$mz
    expect_equal(res_json, res_all_json$mz)

    expect_equal(be_json$dataOrigin, dataOrigin(be_json))
    expect_equal(be_json$dataStorage, dataStorage(be_json))

    res_json <- spectraData(be_json)
    expect_equal(res_json$scanIndex, be_json$scanIndex)
    expect_equal(res_json$library_spectrum_name, be_json$library_spectrum_name)

    expect_error(be_json$not_exist, "not available")
})

test_that("spectraNames,MsBackendMzSpecLib works", {
    expect_equal(spectraNames(be), c("1", "2"))
    expect_equal(spectraNames(be_json), c("1", "2"))
})
