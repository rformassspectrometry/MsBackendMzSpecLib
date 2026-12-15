#' Number of spectra of a `MsBackendMzSpecLib` object (JSON format)
#'
#' In the JSON format object each row of the `@index` slot corresponds to one
#' spectrum.
#'
#' @param x `MsBackendMzSpecLib` object.
#'
#' @return `integer(1)` with the number of spectra.
#'
#' @author Gabriele Tomè
#'
#' @noRd
.length_json <- function(x) {
    nrow(x@index)
}

#' @title Initialize MsBackendMzSpecLib object from mzSpecLib JSON files
#'
#' @description
#'
#' Initialize the `MsBackendMzSpecLib` object `x` from mzSpecLib JSON files:
#' - iterate over the files and, for each file, read the library header and
#'   build the spectra index.
#' - combine the per-file indices in the `@index` slot and  the per-file
#'   headers in the `@header` slot.
#' - store the number of spectra in the `@nspectra` slot.
#'
#' @param x `MsBackendMzSpecLib` object.
#'
#' @param file `character` specifying mzSpecLib JSON file names.
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @author Gabriele Tomè
#'
#' @importFrom BiocParallel bplapply
#'
#' @importFrom BiocParallel bpparam
#'
#' @return initialized `MsBackendMzSpecLib` object
#'
#' @noRd
.initialize_json <- function(x, file = character(), BPPARAM = bpparam()){
    L <- bplapply(seq_len(length(file)), .open_mzspeclib_json,
                    file = file, BPPARAM = BPPARAM)

    x@fileNames <- file
    x@index <- do.call(rbind, lapply(L, "[[", 1))
    x@header <- do.call(rbind, lapply(L, "[[", 2))
    x@nspectra <- .length_json(x)
    x
}

#' Import one mzSpecLib JSON file: spectra index and library header
#' Reads the library-level attributes (JSON pointer `"/attributes"`) as the
#' header and counts the spectra of the file by the number of `"mzs"` fields
#' (one per spectrum), without parsing the spectra themselves.
#'
#' @param i `integer(1)` index of the file to import in `file`.
#'
#' @param file `character` with the paths of the mzSpecLib JSON files.
#'
#' @return `list` with 2 elements:
#'     - `index`: `data.frame` with one row per spectrum and columns `file`
#'           (file index `i`), `tag`, `kind`, `attrset`, `key`, `start`
#'           and `end`. Only `file` is filled; the other columns are empty
#'           placeholders, kept for consistency with the text format index.
#'     - `header`: `data.frame` with the library attributes and columns
#'           `file`, `group`, `accession`, `name` and `value`.
#'
#' @note The spectra are counted with the system `grep` and `wc` commands,
#'     so they must be available on the system.
#'
#' @importFrom RcppSimdJson fload
#'
#' @importFrom stats setNames
#'
#' @author Gabriele Tomè
#'
#' @noRd
.open_mzspeclib_json <- function(i, file) {
    header <- setNames(fload(file[i], query = "/attributes"),
                c("accession", "name", "value", "group", "value_accession"))
    header$file <- i

    nspectra <- as.integer(system2("grep", c("-o", shQuote('"mzs"'),
                            shQuote(file[i]), "|", "wc", "-l"), stdout = TRUE))

    list(index = data.frame(file = rep(i, nspectra), tag = character(nspectra),
                        kind = character(nspectra), attrset = logical(nspectra),
                        key = seq_len(nspectra), start = numeric(nspectra),
                        end = numeric(nspectra)),
         header = header[, c("file", "group", "accession", "name", "value")])
}

#' Get the spectra data of a `MsBackendMzSpecLib` object (JSON format)
#'
#' For each file, reads the attributes of each spectrum and the global
#' `spectrum_attribute_sets`, merges them and converts them into spectra
#' variables. The `dataOrigin` and `dataStorage` variables are set from
#' the file names.
#'
#' @param x `MsBackendMzSpecLib` object.
#'
#' @param columns `character` with the spectra variables to return. Defaults
#'     to `spectraVariables(x)`.
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @return `DataFrame` with one row per spectrum and the spectra variables
#'     defined in `columns` as columns. Missing core spectra variables are
#'     filled with `NA`.
#'
#' @author Gabriele Tomè
#'
#' @importFrom Spectra coreSpectraVariables fillCoreSpectraVariables
#'
#' @importFrom BiocParallel bplapply bpparam
#'
#' @importFrom data.table rbindlist
#'
#' @importFrom IRanges NumericList
#'
#' @importFrom S4Vectors DataFrame make_zero_col_DFrame as.data.frame
#'
#' @importFrom S4Vectors cbind extractCOLS
#'
#' @importFrom methods as getMethod
#'
#' @noRd
.spectra_data_json <- function(x, columns = spectraVariables(x),
                            BPPARAM = bpparam()) {
    res <- getMethod("spectraData", "MsBackendCached")(x, columns = columns)
    if (is.null(res))
        res <- make_zero_col_DFrame(length(x))
    read_peaks <- any(.BASE_PEAK_COLS %in% columns)
    core_vars <- names(coreSpectraVariables())

    files <- unique(x@index$file)
    sps_list <- bplapply(seq_along(files), function(f_i) {
        idx_file <- x@index[x@index$file == f_i, ]
        mtd <- .read_json(x,
                    c(sprintf("/spectra/%d/attributes", idx_file$key - 1),
                      "/spectrum_attribute_sets"), FALSE)[[f_i]]
        N <- length(mtd)
        spectra_data <- lapply(seq_len(N-1), function(i) {
            idx_si <- idx_file$key[i]
            mtd_df <- .merge_spectrum_mtd_section_json(idx_si, mtd[[i]],
                                                        mtd[[N]])
            r <- as(.spectrum_variables(idx_si, mtd_df), "DataFrame")
            if (read_peaks) {
                if ("mz" %in% columns)
                    r$mz <- NumericList(.read_json(x,
                        sprintf("/spectra/%d/mzs", idx_si-1))[[f_i]],
                        compress = FALSE)
                if ("intensity" %in% columns)
                    r$intensity <- NumericList(.read_json(x,
                        sprintf("/spectra/%d/intensities", idx_si-1))[[f_i]],
                        compress = FALSE)
            }
            as.data.frame(r)
        })
        spectra_data <- rbindlist(spectra_data, fill = TRUE)
        spectra_data$dataOrigin <- basename(x@fileNames[f_i])
        spectra_data$dataStorage <- x@fileNames[f_i]
        spectra_data
    }, BPPARAM = BPPARAM)

    sps <- as(rbindlist(sps_list, fill = TRUE), "DataFrame")
    sps <- cbind(res, sps)
    if ("mz" %in% columns)
        sps$mz <- NumericList(sps$mz, compress = FALSE)
    if ("intensity" %in% columns)
        sps$intensity <- NumericList(sps$intensity, compress = FALSE)
    missing_core_vars <- setdiff(intersect(core_vars, columns), names(sps))
    if (length(missing_core_vars))
        sps <- fillCoreSpectraVariables(sps, missing_core_vars)
    extractCOLS(sps, columns)
}

#' Query the mzSpecLib JSON files of a `MsBackendMzSpecLib` object
#'
#' Reads the elements selected by the JSON pointer(s) `query` from all the
#' files of `x`. Queries that cannot be resolved do not raise an error.
#'
#' @param x `MsBackendMzSpecLib` object.
#'
#' @param query `character` with the JSON pointer(s) to read (e.g.
#'     `"/spectra/0/attributes"`).
#'
#' @param clean `logical(1)` remove from the results the `NULL` values generated
#'     by queries that cannot be resolved. (Default: `TRUE`)
#'
#' @return named `list` with one element per file (names are the file
#'     names). Each element contains the result of the query, or a `list`
#'     with one element per query if more than one is provided.
#'
#' @importFrom RcppSimdJson fload
#'
#' @importFrom stats setNames
#'
#' @author Gabriele Tomè
#'
#' @noRd
.read_json <- function(x, query, clean = TRUE) {
    mtd <- fload(x@fileNames, query = query, query_error_ok = TRUE)
    if (length(x@fileNames) == 1){
        mtd_l <- list(mtd)
        res <- setNames(mtd_l, basename(x@fileNames))
    } else
        res <- mtd
    if (clean)
        lapply(res, function(r) Filter(Negate(is.null), r))
    else
        res
}

#' Spectra variables of a `MsBackendMzSpecLib` object (JSON format).
#'
#' @param object A `MsBackendMzSpecLib` object.
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @return `character` with the unique spectra variables of the object.
#'
#' @author Gabriele Tomè
#'
#' @noRd
.spectra_variables_json <- function(object,
                                    BPPARAM = bpparam()) {
    mtd_list <- .read_json(object,
                    c(sprintf("/spectra/%d/attributes", (object@index$key - 1)),
                      "/spectrum_attribute_sets"))

    sps_list <- bplapply(seq_along(mtd_list), function(f_i) {
        mtd <- mtd_list[[f_i]]
        N <- length(mtd)
        spectra_vars <- lapply(seq_len(N-1), function(i) {
            s_idx <- object@index[object@index$file == f_i, ]$key[i]
            mtd_df <- .merge_spectrum_mtd_section_json(s_idx, mtd[[i]],
                                                        mtd[[N]])
            spectra_data <- .spectrum_variables(s_idx, mtd_df)
            names(spectra_data)
        })
        spectra_vars
    }, BPPARAM = BPPARAM)
    c(unique(unlist(sps_list)), c("mz", "intensity",
                                  "dataOrigin", "dataStorage"))
}

#' Merge global spectrum metadata with spectrum specific metadata (JSON
#' format)
#'
#' @param scanIndex `integer(1)` with the scanIndex of the Spectrum.
#'
#' @param mtd_spectra `data.frame` with the attributes of the spectrum.
#'
#' @param mtd_all_spectrum named `list` of `data.frame`s with the general
#'     spectrum attribute sets (`"/spectrum_attribute_sets"`).
#'
#' @return `data.frame` with merged and filtered spectrum metadata, with
#'     columns `group`, `accession`, `name`, `value`, `spectra_variable` and
#'     `repeatable`.
#'
#' @importFrom data.table rbindlist
#'
#' @importFrom dplyr left_join
#'
#' @importFrom stats setNames
#'
#' @noRd
.merge_spectrum_mtd_section_json <- function(scanIndex, mtd_spectra,
                                             mtd_all_spectrum){
    base_mtd_df <- data.frame("cv_param_group" = integer(),
                        "accession" = character(), "name" = character(),
                        "value" = character(), "spectra_variable" = character())
    mtd_spectra$spectra_variable <-
                spectraVariableFromCvTerm(mtd_spectra$accession)
    if(is.list(mtd_spectra$value))
        mtd_spectra$value <- unlist(mtd_spectra$value, recursive = FALSE)

    mtd_spectra <- rbindlist(list(base_mtd_df, mtd_spectra), fill = TRUE)
    ## Precedence: own terms > AttributeSet from last to first
    ## Attribute set name: "MS:1003212"
    ## Need to merge by spectrum Id and attribute set name
    attr_set_names <- .header_value(mtd_spectra, "MS:1003212")
    if (any(lapply(mtd_all_spectrum, nrow) != 0)) {
        mtd_all_spectrum <- rev(mtd_all_spectrum)
        mtd_global <- rbindlist(mtd_all_spectrum[grepl(
                        paste("all", scanIndex, attr_set_names, sep = "|",
                                collapse = "|"),
                        names(mtd_all_spectrum))], fill = TRUE)
        mtd_global$spectra_variable <-
                    spectraVariableFromCvTerm(mtd_global$accession)
        mtd_spectra <- rbindlist(list(mtd_spectra, mtd_global), fill = TRUE)
    }
    if (any(cv_term <- !is.na(mtd_spectra$value_accession))) {
        mtd_spectra[cv_term, "value"] <- paste0(
                        mtd_spectra[cv_term, ]$value_accession, "|",
                        mtd_spectra[cv_term, ]$value)
    }
    mtd_spectra <- setNames(mtd_spectra[, c("cv_param_group", "accession",
                                        "name", "value", "spectra_variable")],
            c("group", "accession", "name", "value", "spectra_variable"))

    ## Parse other attribute: MS:1003275, MS:1003276
    if (!all(is.na(.header_value(mtd_spectra, "MS:1003275")))){
        mtd_spectra <- .parse_other_attributes(mtd_spectra)
    }
    ## Filter not allowed repeated fields
    mtd <- left_join(mtd_spectra,
                    .VARMAP[, c("spectra_variable", "repeatable")],
                    by = "spectra_variable")
    mtd <- mtd[!duplicated(mtd$spectra_variable) |
        mtd$repeatable | is.na(mtd$repeatable), ]
    ## Update names Unit columns
    units <- which(mtd$accession == "UO:0000000")
    mtd$spectra_variable[units] <- paste(mtd$spectra_variable[units-1], "Unit",
                                        sep = "")
    mtd[is.na(mtd$spectra_variable), "spectra_variable"] <-
            mtd[is.na(mtd$spectra_variable), "name"]
    mtd
}

#' Get the peaks variables of a `MsBackendMzSpecLib` object (JSON format)
#'
#' The additional peaks variables are defined only for spectra that have a
#' `peak_annotations` field; they are taken from the `peak attribute`
#' (`MS:1003254`) terms of the merged spectrum metadata.
#'
#' @param x A `MsBackendMzSpecLib` object.
#'
#' @param index `integer` with index of the spectra to get the peaks variables.
#'     If `NULL` (default) use the precomputed `@peaksVariables` slot.
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @return `character` of peaks variables for each spectrum, in the format
#'     `"<value accession>|<value>"` with multiple variables separated by
#'     `"&&"`; `NA` for spectra without additional peaks variables.
#'
#' @author Gabriele Tomè
#'
#' @noRd
.peaks_variables_json <- function(x, index = NULL, BPPARAM = bpparam()) {
    if (length(x@peaksVariables) & is.null(index)) {
        x@peaksVariables
    } else {
        ## Check presence annotation field
        peak_anno <- .read_json(x,
                c(sprintf("/spectra/%d/peak_annotations",
                            (x@index$key - 1))))

        ## Annotation field must be present if there are additional columns
        additional_cols <- if (any(!vapply(peak_anno, is.null, logical(1)))) {
            field <- "MS:1003254"
            mtd_list <- .read_json(x,
                    c(sprintf("/spectra/%d/attributes", (x@index$key - 1)),
                      "/spectrum_attribute_sets"))

            peaks_vars_list <- bplapply(seq_along(mtd_list), function(f_i) {
                mtd <- mtd_list[[f_i]]
                N <- length(mtd)
                lapply(seq_len(N-1), function(i) {
                    s_idx <- x@index$key[i]
                    mtd_df <- .merge_spectrum_mtd_section_json(s_idx, mtd[[i]],
                                                                mtd[[N]])
                    if (field %in% mtd_df$accession) {
                        unique(paste0(
                            mtd_df[mtd_df$accession == field, "value"],
                            collapse = "&&"))
                    } else
                        NA_character_
                })
            }, BPPARAM = BPPARAM)
        } else {
            NA_character_
        }
        unlist(additional_cols, recursive = FALSE)
    }
}

#' Get the peaks data of a `MsBackendMzSpecLib` object (JSON format)
#'
#' Reads the requested peaks variables of each spectrum from the JSON fields
#' `mzs` (`"mz"`), `intensities` (`"intensity"`), `peak_annotations`
#' (`"annotation"`) and `aggregations` (any other peaks variable), and binds
#' them column-wise in one table per spectrum.
#'
#' @param x A `MsBackendMzSpecLib` object.
#'
#' @param columns `character` with the peaks variables to return. Defaults
#'     to `c("mz", "intensity")`.
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @return `list` of `data.frame`s, one per spectrum, with the peaks
#'     variables defined in `columns`.
#'
#' @author Gabriele Tomè
#'
#' @importFrom BiocParallel bplapply bpparam
#'
#' @importFrom data.table cbindlist as.data.table
#'
#' @importFrom stats setNames
#'
#' @noRd
.peaks_data_json <- function(x, columns = c("mz", "intensity"),
                            BPPARAM = bpparam()) {
    col_query <- c(
        if("mz" %in% columns)
            sprintf("/spectra/%d/mzs", (x@index$key - 1)),
        if("intensity" %in% columns)
            sprintf("/spectra/%d/intensities", (x@index$key - 1)),
        if("annotation" %in% columns)
            sprintf("/spectra/%d/peak_annotations", (x@index$key - 1)),
        if(length(setdiff(columns, .BASE_PEAK_COLS)))
            sprintf("/spectra/%d/aggregations", (x@index$key - 1))
    )
    peak_list_df <- .read_json(x, col_query, clean = FALSE)

    sps_list <- bplapply(seq_along(peak_list_df), function (f_i) {
        peak_table <- peak_list_df[[f_i]]
        N <- nrow(x@index[x@index$file == f_i, ])
        peaks_data <- lapply(seq_len(N), function(i) {
            subset_idx <- (N * (seq_len(length(peak_table)/N)-1) + i)
            peak_dt <- cbindlist(lapply(peak_table[subset_idx], as.data.table))

            peaks_var <- peaksVariables(x,
                                        x@index$key[i])[seq_len(ncol(peak_dt))]
            peak_dt <- setNames(peak_dt,
                                make.names(peaks_var))

            col <- make.names(intersect(columns, peaks_var))
            as.data.frame(peak_dt[, ..col])
        })
        peaks_data
    }, BPPARAM = BPPARAM)
    unlist(sps_list, recursive = FALSE)
}

#' Subset the `MsBackendMzSpecLib` by index `i`.
#'
#' `@index` slot is subset and ordered according to `i`.
#' `@fileNames` is only subset but **not** re-ordered!
#'
#' @param x `MsBackendMzSpecLib`
#'
#' @param i `integer` vector with the **same** length than `x`.
#'
#' @return subset `MsBackendMzSpecLib`.
#'
#' @author Gabriele Tomè
#'
#' @noRd
.subset_backend_json <- function(x, i) {
    if(!length(i))
        return(MsBackendMzSpecLib())

    idx <- x@index
    sub_idx <- idx[i, , drop = FALSE]
    if (all(is.na(sub_idx)))
        stop("subscript out of bounds")

    slot(x, "index", check = FALSE) <- sub_idx
    slot(x, "fileNames", check = FALSE) <- x@fileNames[unique(x@index$file)]
    slot(x, "nspectra", check = FALSE) <- nrow(sub_idx)
    x
}
