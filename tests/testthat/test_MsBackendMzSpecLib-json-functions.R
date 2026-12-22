test_that(".initialize_json() works", {
    x <- MsBackendMzSpecLib()
    res <- .initialize_json(x, file = small_file_json)

    expect_s4_class(res, "MsBackendMzSpecLib")
    expect_equal(res@fileNames, small_file_json)
    expect_equal(nrow(res@index), 2L)
    expect_equal(unique(res@index$file), 1L)
    expect_equal(nrow(res@header), 3L)
})

test_that(".open_mzspeclib_json() works", {
    res <- .open_mzspeclib_json(1, small_file_json)
    expect_named(res, c("index", "header"))
    expect_equal(names(res$index),
                     c("file", "tag", "kind", "attrset", "key", "start",
                       "end"))
    expect_true(all(res$index$file == 1L))
    expect_equal(nrow(res$index), 2L)
    expect_equal(.header_value(res$header, "MS:1003188"), "mini")
    expect_equal(nrow(res$header), 3L)

    ## Open example file
    res_test <- .open_mzspeclib_json(1, test_file_json)
    expect_equal(nrow(res_test$index), 10L)
    expect_equal(nrow(res_test$header), 15L)
    expect_equal(.header_value(res_test$header, "MS:1003188"),
                     "fetal_brain_tiny_consensus_td")
})

test_that(".merge_spectrum_mtd_section_json works", {
    be_test <- backendInitialize(MsBackendMzSpecLib(), small_file_opt_json)
    mtd_list <- .read_json(be_test,
                c(sprintf("/spectra/%d/attributes", (be_test@index$key - 1)),
                      "/spectrum_attribute_sets"))
    mtd <- mtd_list[[1]]
    N <- length(mtd)

    mtd_1 <- .merge_spectrum_mtd_section_json(1L, mtd[[1L]], mtd[[N]])
    expect_equal(colnames(mtd_1), c("group", "accession", "name", "value",
                                    "spectra_variable","repeatable"))
    expect_false(anyNA(mtd_1$spectra_variable))
    ## Own term and global term are both present
    expect_equal(mtd_1$value[mtd_1$accession == "MS:1003061"], "PEPTIDE/2")
    expect_equal(mtd_1$value[mtd_1$accession == "MS:1003254"], "optional_col")
    expect_equal(mtd_1$value[mtd_1$accession == "MS:1000511"], "2")
    ## Analyte / Interpretation sections are not part of the spectrum metadata
    expect_false("MS:1000888" %in% mtd_1$accession)
    expect_false("MS:1003208" %in% mtd_1$accession)

    ## Empty list of global tables
    mtd_no_global <- .merge_spectrum_mtd_section_json(1L, mtd[[1L]], list())
    expect_false("MS:1000511" %in% mtd_no_global$accession)
    expect_true("MS:1003061" %in% mtd_no_global$accession)

    ## Precedence: own terms > global terms
    own <- data.frame("accession" = "MS:1000511", "name" = "ms level",
                        "value" = "1")
    mtd_priority <- .merge_spectrum_mtd_section_json(1L, own, mtd[[N]])
    expect_equal(mtd_priority$value[mtd_priority$accession == "MS:1000511"],
                "1")

    ## Not-repeatable fields are only kept once
    dup <- data.frame("accession" = "MS:1000511", "name" = "ms level",
                        "value" = "1")
    mtd_dup <- .merge_spectrum_mtd_section_json(1L, dup, mtd[[N]])
    expect_equal(sum(mtd_dup$accession == "MS:1000511"), 1L)
    expect_equal(mtd_dup$value[mtd_dup$accession == "MS:1000511"], "1")

    ## Case study
    mtd_list <- .read_json(be_test_file_json,
        c(sprintf("/spectra/%d/attributes", (be_test_file_json@index$key - 1)),
                      "/spectrum_attribute_sets"))
    mtd <- mtd_list[[1]]
    N <- length(mtd)

    mtd_1 <- .merge_spectrum_mtd_section_json(2L, mtd[[2L]], mtd[[N]])
    expect_equal(colnames(mtd_1), c("group", "accession", "name", "value",
                                    "spectra_variable","repeatable"))
    expect_false(anyNA(mtd_1$spectra_variable))

})

test_that(".peaks_data_json works", {
    cols <- c("mz", "intensity", "annotation")

    p_all <- .peaks_data_json(be_json, cols,
                                BPPARAM = BiocParallel::SerialParam())
    expect_true(is.list(p_all))
    expect_equal(length(p_all), 2)
    p1 <- p_all[[1]]
    expect_equal(colnames(p1), cols)
    expect_equal(nrow(p1), 2L)
    expect_equal(p1$mz, c(100.1, 200.2))
    expect_equal(p1$intensity, c(10, 20))
    expect_equal(p1$annotation, c("b2", "y3"))

    ## With optional columns
    be_test <- backendInitialize(MsBackendMzSpecLib(), small_file_opt_json)
    cols_test <- peaksVariables(be_test, index = 1L)
    p2_all <- .peaks_data_json(be_test, cols_test,
                                BPPARAM = BiocParallel::SerialParam())
    expect_true(is.list(p2_all))
    expect_equal(length(p2_all), 2)
    p2 <- p2_all[[1]]
    expect_equal(nrow(p2), 2L)
    expect_equal(p2$mz, c(100.1, 200.2))
    expect_equal(p2$intensity, c(10, 20))
    expect_equal(p2$annotation, c("b2", "y3"))
    expect_equal(p2$optional_col, c(1, 2))
})

test_that(".peaks_variables works", {
    be_test <- backendInitialize(MsBackendMzSpecLib(), small_file_opt_json,
                                BPPARAM = BiocParallel::SerialParam())
    pkv <- .peaks_variables(be_test, BPPARAM = BiocParallel::SerialParam())
    expect_equal(pkv, c("mz", "intensity", "annotation", "optional_col"))
})

test_that(".subset_backend_json works", {
    expect_equal(.subset_backend_json(be_json, NULL), MsBackendMzSpecLib())
})
