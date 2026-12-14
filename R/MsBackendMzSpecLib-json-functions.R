## Functions
.length_json <- function(x) {
    nrow(x@index)
}

.initialize_json <- function(x, file = character(), BPPARAM = bpparam()){
    L <- bplapply(seq_len(length(file)), .open_mzspeclib_json,
                    file = file, BPPARAM = BPPARAM)

    x@fileNames <- file
    x@index <- do.call(rbind, lapply(L, "[[", 1))
    x@index$key <- seq_len(.length_json(x))
    x@header <- do.call(rbind, lapply(L, "[[", 2))
    x@nspectra <- .length_json(x)
    x
}

#' Import one file: tag index, header and spectra variables
#' @noRd
.open_mzspeclib_json <- function(i, file) {
    header <- setNames(fload(file[i], query = "/attributes"),
                c("accession", "name", "value", "group", "value_accession"))
    header$file <- i

    nspectra <- as.integer(system2("grep", c("-o", shQuote('"mzs"'),
                            shQuote(file[i]), "|", "wc", "-l"), stdout = TRUE))

    list(index = data.frame(file = rep(i, nspectra), tag = character(nspectra),
                        kind = character(nspectra), attrset = logical(nspectra),
                        key = character(nspectra), start = numeric(nspectra),
                        end = numeric(nspectra)),
         header = header[, c("file", "group", "accession", "name", "value")])
}

.spectra_data_json <- function(x, columns = spectraVariables(x),
                            BPPARAM = bpparam()) {
    res <- getMethod("spectraData", "MsBackendCached")(x, columns = columns)
    if (is.null(res))
        res <- make_zero_col_DFrame(length(x))
    read_peaks <- any(.BASE_PEAK_COLS %in% columns)
    core_vars <- names(coreSpectraVariables())

    mtd_list <- .read_json(x,
                    c(sprintf("/spectra/%d/attributes", (x@index$key - 1)),
                      "/spectrum_attribute_sets"))
    sps_list <- bplapply(seq_along(mtd_list), function(f_i) {
        mtd <- mtd_list[[f_i]]
        N <- length(mtd)
        spectra_data <- lapply(seq_len(N-1), function(i) {
            s_idx <- x@index$key[i]
            mtd_df <- .merge_spectrum_mtd_section_json(s_idx, mtd[[i]],
                                                        mtd[[N]])
            r <- as(.spectrum_variables(s_idx, mtd_df), "DataFrame")
            ## TODO: Read peaks table
            if (read_peaks) {
                # p_tbl <- .peaks_data_json(x)
                if ("mz" %in% columns)
                    r$mz <- NumericList(.read_json(x,
                        sprintf("/spectra/%d/mzs", s_idx-1)), compress = FALSE)
                if ("intensity" %in% columns)
                    r$intensity <- NumericList(.read_json(x,
                            sprintf("/spectra/%d/intensities", s_idx-1)),
                                                compress = FALSE)
            }
            as.data.frame(r)
        })
        spectra_data <- rbindlist(spectra_data, fill = TRUE)
        spectra_data$dataOrigin <- basename(x@fileNames[f_i])
        spectra_data$dataStorage <- x@fileNames[f_i]
        spectra_data
    })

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

.read_json <- function(x, query) {
    mtd <- fload(x@fileNames, query = query, query_error_ok = TRUE)
    if (length(x@fileNames) == 1){
        mtd_l <- list(mtd)
        setNames(mtd_l, basename(x@fileNames))
    } else
        mtd
}

.spectra_variables_json <- function(object,
                                    BPPARAM = bpparam()) {
    mtd_list <- .read_json(object,
                    c(sprintf("/spectra/%d/attributes", (object@index$key - 1)),
                      "/spectrum_attribute_sets"))

    sps_list <- bplapply(seq_along(mtd_list), function(f_i) {
        mtd <- mtd_list[[f_i]]
        N <- length(mtd)
        spectra_vars <- lapply(seq_len(N-1), function(i) {
            s_idx <- object@index$key[i]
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

#' @importFrom data.table rbindlist
#'
#' @noRd
.merge_spectrum_mtd_section_json <- function(scanIndex, mtd_spectra,
                                             mtd_all_spectrum){
    mtd_spectra$spectra_variable <-
                spectraVariableFromCvTerm(mtd_spectra$accession)
    if(is.list(mtd_spectra$value))
        mtd_spectra$value <- unlist(mtd_spectra$value, recursive = FALSE)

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
        mtd_spectra <- rbind(mtd_spectra, mtd_global)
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
                        value_acc_match <- match(
                                    mtd_df[mtd_df$accession == field, "value"],
                                    mtd[[i]]$value)
                        value_acc <- mtd[[i]][value_acc_match,
                                              "value_accession"]
                        unique(paste0(value_acc, "|",
                               mtd_df[mtd_df$accession == field, "value"], collapse = "&&"))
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

#' @importFrom data.table cbindlist as.data.table
#'
#' @noRd
.peaks_data_json <- function(x, columns = c("mz", "intensity"),
                            BPPARAM = bpparam()) {
    N <- length(x)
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
    peak_list_df <- .read_json(x, col_query)

    sps_list <- bplapply(seq_along(peak_list_df), function (f_i) {
        peak_table <- peak_list_df[[f_i]]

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
