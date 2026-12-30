### =========================================================================
### Internal helpers copied from rtracklayer/R/io.R
### -------------------------------------------------------------------------

.parseURI <- BiocIO:::.parseURI

uriIsLocal <- function(x) {
    x[["scheme"]] == "file" || x[["scheme"]] == ""
}

## Replaces rtracklayer's checkArgFormat(), which compares 'format' with the
## class name and so rejects "2bit" when 'con' is a TwoBitFile object.
checkTwoBitFormat <- function(format) {
    if (!isSingleString(format) || !(tolower(format) %in% c("2bit", "twobit")))
        stop("'format' must be \"2bit\" or \"twoBit\" (case insensitive)")
}
