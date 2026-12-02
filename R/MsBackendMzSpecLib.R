#' @title MsBackend for mzSpecLib files
#'
#' @name MsBackendMzSpecLib
#'
#' @aliases MsBackendMzSpecLib MsBackendMzSpecLib-class [,MsBackendMzSpecLib-method
#'
#' @description
#'
#' The `MsBackendMzSpecLib` [Spectra::MsBackend] backend provides an interface
#' to read and import mass spectrometry data (along with annotations) from data
#' files in the HUPO-PSI
#' [*mzSpecLib*](https://hupo-psi.github.io/mzSpecLib/index.html) format.
#' Through this backend, such files can then be directly used with a
#' [Spectra::Spectra] object.
#'
#' All spectra and analyte metadata information from the mzSpecLib file(s) are
#' available as [Spectra::spectraVariables()] in the `Spectra` object. The
#' mapping of the spectra attribute names (controlled vocabulary terms) to
#' spectra variable names can be listed by the
#' `spectraVariableMapping(MsBackendMzSpecLib())` function. See also the
#' [mzSpecLib documentation](https://hupo-psi.github.io/mzSpecLib/specification/metadata.html)
#' for more information on spectra attributes and the names and details for
#' the individual controlled vocabulary (CV) terms.
#'
#' @section Available methods:
#'
#' The methods listed below are specifically implemented for
#' `MsBackendMzSpecLib`. The backend inherits and thus supports all other
#' methods from the [Spectra::MsBackend] class.
#'
#' - `$`: access any of the `spectraVariables` of the backend.
#'
#' - `[`: subset the backend. Only subsetting by element (*row*/`i`) is
#'   allowed. First the `@index` slot of `object` is subsetted and then the
#'   `fileNames` slots are subsetted accordingly.
#'
#' - `backendInitialize()`: initializes `object` (the `MsBackendMzSpecLib`
#'   object) using mzSpecLib data files whose path is specified by `files`.
#'   This method is supposed to be called right after creating a
#'   `MsBackendMzSpecLib` object with `MsBackendMzSpecLib()` function.
#'
#' - `dataStorage()`: gets a `character` of length equal to the number of
#'   spectra in `object` with the names of the original file where each
#'   spectrum is stored.
#'
#' - `peaksData()`: gets the peak data of the spectra in the backend.
#'   Returns a `list` of `data.frame` with columns defined by parameter
#'   `columns` (which defaults to `columns = c("mz", "intensity")`. Use
#'   `peaksVariables()` to list all supported and available columns for a
#'   backend. The length of the `list` is equal to the number of spectra in
#'   `object`.
#'
#' - `peaksVariables()`: gets the supported peak variables (columns) for the
#'   backend.
#'
#' - `spectraData()`: gets spectra variables (specified by `columns`) from
#'   `object`.
#'
#' - `spectraNames()`: gets the spectra names.
#'
#' - `spectraVariables()`: returns a `character` vector with the spectra
#'   variables names of core spectra variables defined in the Spectra package
#'   and other additional variables contained in `object`.
#'   Note that also `"mz"` and `"intensity"` (which are by default not returned
#'   by the `spectraVariables,Spectra` method) are returned.
#'
#' @details
#' The `MsBackendMzSpecLib` is composed of four elements:
#' - `fileNames`: `character` vector with the associated files;
#' - `index`: `data.frame` with basic information for each section in the
#'   file. For each tag, it reports which tag it is, whether it is an
#'   AttributeSet tag, and its identifier key (if present), along with the
#'   start and end positions in the file and, if it is a spectrum, the start of
#'   the peak subsection;
#' - `header`: `data.frame` with the first parsed section of the file
#'   containing the file metadata.
#' - `peaksVariables`: `character` vector with the names of the peak variables.
#'
#'
#' @param BPPARAM Parameter object defining the parallel processing
#'   setup to import data in parallel. Defaults to `BPPARAM = bpparam()`.
#'   See [BiocParallel::bpparam()] for more information.
#'
#' @param columns For `spectraData()`: names of the spectra variables to extract
#'   from `object`. For `peaksData()`: names of the peak variables to extract.
#'   Defaults to `columns = c("mz", "intensity")`.
#'
#' @param drop For `[`: not considered.
#'
#' @param files `character` specifying mzSpecLib file names.
#'
#' @param index `integer(1)` For `peaksVariables()`: index of the desired
#'     spectrum.
#'
#' @param i For `[`: `integer`, `logical` to subset the object.
#'
#' @param j For `[`: not supported.
#'
#' @param name For `$`: the name of the variable to access.
#'
#' @param object A `MsBackendMzSpecLib` object
#'
#' @param x A `MsBackendMzSpecLib` object
#'
#' @param ... For `spectraVariableMapping()`: ignored.
#'
#' @author Johannes Rainer, Gabriele Tomè
#'
#' @rdname MsBackendMzSpecLib
#'
#' @exportClass MsBackendMzSpecLib
#'
#' @return See information for the respective function.
#'
#' @seealso The HUPO-PSI mzSpecLib specification,
#'   <https://www.psidev.info/mzspeclib>.
#'
#' @examples
#'
#' ## List the mapping of spectra variables and mzSpecLib spectrum attributes
#' spectraVariableMapping(MsBackendMzSpecLib())
#'
#' fl <- system.file("examples", "fetal_brain_tiny.mzspeclib.txt",
#'                  package = "MsBackendMzSpecLib")
#'
#' ## Create a MsBackend instance for that file
#' be <- backendInitialize(MsBackendMzSpecLib(), fl)
#' be
#'
#' spectraData <- spectraData(be)
#' head(spectraData)
#'
#' peaksData <- peaksData(be)
#' head(peaksData[[1]])
#'
setClass(
    "MsBackendMzSpecLib",
    contains = "MsBackendCached",
    slots = c(fileNames = "character",
              index = "data.frame",
              header = "data.frame",
              peaksVariables = "character"),
    prototype = prototype(
        fileNames = character(),
        index = data.frame(tag = character(), kind = character(),
                            attrset = logical(), key = character(),
                            start = numeric(), end = numeric(),
                            file = integer()),
        header = data.frame(group = integer(), accession = character(),
                            name = character(), value = character(),
                            file = integer()),
        peaksVariables = character(),
        readonly = TRUE,
        version = "0.1"))

#' @importMethodsFrom Spectra spectraVariables
#'
#' @rdname MsBackendMzSpecLib
setMethod("spectraVariables", "MsBackendMzSpecLib",
          function(object, ...) {
              if (!length(object@spectraVariables)) {
                  union(callNextMethod(object), .spectra_variables(object))
              } else {
                  callNextMethod(object)
              }
          })

#' @importMethodsFrom Spectra spectraVariableMapping
#'
#' @rdname MsBackendMzSpecLib
#'
#' @exportMethod spectraVariableMapping
setMethod("spectraVariableMapping", "MsBackendMzSpecLib",
          function(object, ...) {
              .SV2CV
          })

#' @importFrom methods validObject
setValidity("MsBackendMzSpecLib", function(object) {
    msg <- NULL
    if (nrow(object@index) &&
        !all(object@index$file %in% seq_along(object@fileNames)))
        msg <- c(msg, "'index$file' must point into 'fileNames'")
    if (length(msg)) msg
    else TRUE
})

#' @importMethodsFrom Spectra backendInitialize
#'
#' @importClassesFrom Spectra MsBackendCached
#'
#' @importFrom methods callNextMethod
#'
#' @rdname MsBackendMzSpecLib
setMethod("backendInitialize", signature = "MsBackendMzSpecLib",
          function(object, files, ..., BPPARAM = bpparam()) {
    if (missing(files))
        stop("Parameter 'files' is mandatory for 'MsBackendMzSpecLib'",
             call. = FALSE)
    if (!is.character(files))
        stop("Parameter 'files' is expected to be a character vector",
            " with the files names from where data should be",
            " imported", call. = FALSE)
    if (!length(files))
        return(object)
    files <- normalizePath(files, mustWork = FALSE)
    msg <- Spectra:::.valid_ms_backend_files_exist(files)
    if (length(msg))
        stop(msg, call. = FALSE)

    object <- .initialize(object, files, BPPARAM)

    ## Initialize cached backend
    object <- callNextMethod(
        object, nspectra = length(object),
        spectraVariables = spectraVariables(object))
    object@peaksVariables <- peaksVariables(object)
    validObject(object)
    object
          })

#' @rdname MsBackendMzSpecLib
#'
#' @importFrom methods show
setMethod("show", "MsBackendMzSpecLib", function(object) {
    ver <- .header_value(object@header, "MS:1003190")[1L] ## library version
    lfv <- .header_value(object@header, "MS:1003186")[1L] ## library format v
    cat("MsBackendMzSpecLib with", length(object), "spectra\n")
    cat(" library format version: ", lfv, "\n")
    cat(ifelse(!is.na(ver), paste0(" library version: ", ver, "\n"), ""))
    cat(" files: \n\t", paste(object@fileNames, collapse = "; \n\t"), "\n")
})

#' @rdname MsBackendMzSpecLib
#'
#' @importFrom methods callNextMethod
#'
#' @exportMethod length
setMethod("length", "MsBackendMzSpecLib", function(x) {
    sum(x@index$kind == "Spectrum" & !x@index$attrset)
})

#' @importMethodsFrom Spectra spectraData
#'
#' @rdname MsBackendMzSpecLib
#'
#' @importFrom Spectra coreSpectraVariables
#'
#' @importFrom data.table rbindlist
#'
#' @importFrom BiocParallel bplapply bpparam
#'
#' @importFrom IRanges NumericList
#'
#' @importFrom S4Vectors DataFrame
setMethod("spectraData", "MsBackendMzSpecLib",
        function(object, columns = spectraVariables(object),
                 BPPARAM = bpparam()) {
        read_peaks <- any(.BASE_PEAK_COLS %in% columns)
        valid_cols <- intersect(columns, spectraVariables(object))
        core_vars <- coreSpectraVariables()

        sps_list <- lapply(seq_along(object@fileNames), function (f_i) {
            idx <- object@index[object@index$file == f_i, ]
            is_spectrum <- idx$kind == "Spectrum"
            ## Get global AttributeSet = Spectrum
            set_rows <- which(idx$attrset & is_spectrum)
            metadata_all_spectrum <- setNames(lapply(set_rows, function(j) {
                .parse_attributes(.read_block(object@fileNames[f_i],
                                            idx$start[j], idx$end[j]))
                }), idx$key[set_rows])

            ## Get Metadata from single spectra
            rows <- which(!idx$attrset & is_spectrum)
            spectra_data <- as.data.frame(rbindlist(
                bplapply(rows, function(j) {
                    res <- .spectrum_variables(as.integer(idx$key[j]),
                                .read_block(object@fileNames[f_i], idx$start[j],
                                            idx$peak_line[j]),
                                        metadata_all_spectrum)
                    ## Read peaks table
                    if (read_peaks) {
                        p_tbl <- .peaks_table(idx$key[j], object@fileNames[f_i],
                                              idx, peaksVariables(object))
                        if ("mz" %in% columns)
                            res$mz <- list(p_tbl$mz)
                        if ("intensity" %in% columns)
                            res$intensity <- list(p_tbl$intensity)
                    }
                    res
                }, BPPARAM = BPPARAM), fill = TRUE))
            spectra_data$dataOrigin <- basename(object@fileNames[f_i])
            spectra_data$dataStorage <- object@fileNames[f_i]
            ## Add missing columns with NA values
            missing_cols <- setdiff(valid_cols,
                                    intersect(names(spectra_data),
                                              object@spectraVariables))
            spectra_data[missing_cols] <- lapply(
                    core_vars[missing_cols],
                    function(type) {
                        if (is.na(type)) NA
                        else match.fun(paste0("as.", type))(NA)
                    })

            spectra_data[intersect(columns, names(spectra_data))]
        })
        sps <- DataFrame(rbindlist(sps_list, fill = TRUE))
        if ("mz" %in% columns)
            sps$mz <- NumericList(sps$mz, compress = FALSE)
        if ("intensity" %in% columns)
            sps$intensity <- NumericList(sps$intensity, compress = FALSE)
        sps
        })

#' @importMethodsFrom Spectra peaksData
#'
#' @rdname MsBackendMzSpecLib
#'
#' @importFrom Spectra rbindlistWithRownames
#'
#' @importFrom BiocParallel bplapply bpparam
setMethod("peaksData", "MsBackendMzSpecLib",
        function(object, columns = c("mz", "intensity"),
                 BPPARAM = bpparam()) {
            if (!all(columns %in% peaksVariables(object)))
                stop("Some of the requested columns are not available. Use ",
                    "peaksVariables() to list the supported columns.")
            idx_tbl <- object@index
            sps_list <- lapply(seq_along(object@fileNames), function (f_i) {
                idx <- idx_tbl[idx_tbl$file == f_i, ]
                spectrum <- which(!idx$attrset & idx$kind == "Spectrum")
                peaks_data <- bplapply(spectrum, function(s) {
                    peaks_var <- peaksVariables(object, as.integer(idx$key[s]))
                    p_tbl <- .peaks_table(idx$key[s], object@fileNames[f_i],
                                          idx, peaks_var)
                    p_tbl[make.names(intersect(columns, peaks_var))]
                }, BPPARAM = BPPARAM)
                peaks_data
            })
            unlist(sps_list, recursive = FALSE)
        })

#' @importMethodsFrom Spectra peaksVariables
#'
#' @rdname MsBackendMzSpecLib
#'
#' @importFrom stats na.omit
setMethod("peaksVariables", "MsBackendMzSpecLib",
        function(object, index = NULL, ...) {
            attrs <- as.character(.peaks_variables(object, index))
            if (!is.null(index)) {
                attrs <- attrs[index]
                if (anyNA(attrs))
                    attrs <- character()
            }
            attrs <- attrs[!is.na(attrs)]
            unique(c(.BASE_PEAK_COLS, unlist(strsplit(attrs, "&&"))))
        })

#' @importMethodsFrom ProtGenerics extractByIndex
#'
#' @rdname MsBackendMzSpecLib
setMethod("extractByIndex", c("MsBackendMzSpecLib", "ANY"),
        function(object, i) {
    object <- .subset_backend(object, i)
    object <- callNextMethod(object, i = i)
    object
})

#' @importFrom methods "slot<-"
#'
#' @importFrom MsCoreUtils i2index
#'
#' @rdname MsBackendMzSpecLib
setMethod("[", "MsBackendMzSpecLib", function(x, i, j, ..., drop = FALSE) {
    if (missing(i))
        return(x)
    i <- i2index(i, length(x))
    extractByIndex(x, i)
})

#' @importMethodsFrom Spectra dataStorage
#'
#' @rdname MsBackendMzSpecLib
setMethod("dataStorage", "MsBackendMzSpecLib", function(object) {
    if (length(f <- spectraData(object, "dataStorage")))
        f[, 1L]
    else character(0)
})

#' @rdname MsBackendMzSpecLib
setMethod("$", "MsBackendMzSpecLib", function(x, name) {
    if (!name %in% spectraVariables(x))
        stop("spectra variable '", name, "' not available")

    spectraData(x, name)[, 1L]
})

#' @importMethodsFrom Spectra dataStorage
#'
#' @rdname MsBackendMzSpecLib
setMethod("spectraNames", "MsBackendMzSpecLib", function(object) {
    rownames(as.data.frame(spectraData(object)))
})

