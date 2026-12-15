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
#' fl <- system.file("examples", "fetal_brain_tiny.mzSpecLib.txt",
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
          function(object, ..., BPPARAM = bpparam()) {
              if (!length(object@spectraVariables)) {
                  if (!all(object@index$kind == ""))
                      union(callNextMethod(object),
                            .spectra_variables(object, BPPARAM))
                  else
                      union(callNextMethod(object),
                            .spectra_variables_json(object, BPPARAM))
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
    if (!all(object@index$kind == "") &&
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

    ## TODO: improve check
    if (all(endsWith(files, ".json"))) {
        object <- .initialize_json(object, files, BPPARAM)
        object <- callNextMethod(
            object, nspectra = length(object),
            spectraVariables = spectraVariables(object))
    } else {
        object <- .initialize(object, files, BPPARAM)

        ## Initialize cached backend
        object <- callNextMethod(
            object, nspectra = length(object),
            spectraVariables = spectraVariables(object))
    }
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
    cat("MsBackendMzSpecLib with", object@nspectra, "spectra\n")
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
    x@nspectra
})

#' @importMethodsFrom Spectra spectraData
#'
#' @rdname MsBackendMzSpecLib
setMethod("spectraData", "MsBackendMzSpecLib",
        function(object, columns = spectraVariables(object),
                 BPPARAM = bpparam()) {
            if (!all(object@index$kind == ""))
                .spectra_data(object, columns = columns, BPPARAM = BPPARAM)
            else
                .spectra_data_json(object, columns = columns, BPPARAM = BPPARAM)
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
            if(!all(object@index$kind == ""))
                .peaks_data(object, columns, BPPARAM)
            else
                .peaks_data_json(object, columns, BPPARAM)
        })

#' @importMethodsFrom Spectra peaksVariables
#'
#' @rdname MsBackendMzSpecLib
#'
#' @importFrom stats na.omit
setMethod("peaksVariables", "MsBackendMzSpecLib",
        function(object, index = NULL, ..., BPPARAM = bpparam()) {
            if (!all(object@index$kind == ""))
                attrs <- as.character(.peaks_variables(object, index, BPPARAM))
            else
                attrs <- as.character(.peaks_variables_json(object, index,
                                                            BPPARAM))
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
    if (!all(object@index$kind == ""))
        object <- .subset_backend(object, i)
    else
        object <- .subset_backend_json(object, i)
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
    if (length(object) && length(f <- spectraData(object, "dataStorage")))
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

