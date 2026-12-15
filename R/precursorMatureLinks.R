##### Links between mature miRNAs and their precursors ####
##
## Both directions query the miRBaseVersions.db table `mi2mimat`, joined to
## `mimat` (mature) and `mi` (precursor/hairpin) of the same release.
## `mi2mimat.source` says where a link comes from: 'miRBase' (releases
## 6.0-22.0), 'gff3' (23.x, miRBase genome annotation) or 'derived' (23.x,
## other species; see the miRBaseVersions.db documentation).

## miRBase 22.1 is an alias of 22.0 in miRBaseVersions.db: it has no rows of
## its own, so its links are those of 22.0.
.dataVersion = function(version) {
    if (isTRUE(all.equal(version, 22.1))) 22.0 else version;
}

.precursorMatureLinks = function(this, miRNAs, version, from) {

    if (!is.character(miRNAs)) {
        stop(sprintf("Class of miRNAs ('%s') should be 'character'.",
                     class(miRNAs)[1]));
    }
    if (!is.numeric(version) || length(version) != 1L ||
        !(version %in% this@.validVersions)) {
        stop(sprintf("'version' must be one valid miRBase version (see validVersions()), not '%s'.",
                     paste(version, collapse = ", ")));
    }

    inputs = unique(.check(miRNAs));
    inputs = inputs[!is.na(inputs) & nzchar(inputs)];
    nameCol = if (from == "mimat") "m.name" else "h.name";

    df = DBI::dbGetQuery(conn = this@.dbconn, sprintf(
        "SELECT m.name AS mature, m.accession AS mimat,
                h.name AS precursor, h.accession AS mi, x.source AS source
         FROM mi2mimat x
         JOIN mimat m ON m.accession = x.accession_mimat AND m.version = x.version
         JOIN mi h ON h.accession = x.accession_mi AND h.version = x.version
         WHERE x.version = %s AND UPPER(%s) IN (\"%s\")",
        sprintf("%.1f", .dataVersion(version)), nameCol,
        paste(toupper(inputs), collapse = "\", \"")));

    key = if (from == "mimat") df$mature else df$precursor;
    df$input = inputs[match(toupper(key), toupper(inputs))];
    df$version = rep(version, nrow(df));
    df = df[order(match(df$input, inputs), df$mature, df$precursor),
            c("input", "mature", "mimat", "precursor", "mi", "version", "source")];
    rownames(df) = NULL;

    found = toupper(inputs) %in% toupper(key);
    what = if (from == "mimat") "mature miRNA" else "precursor (hairpin)";
    description = data.frame(
        input.miRNA = inputs,
        information = ifelse(found, "OK",
            sprintf("Not listed as a %s in miRBase version %2.1f.", what, version)),
        stringsAsFactors = FALSE);
    if (any(!found)) {
        message(sprintf("\tNot listed as a %s in miRBase version %2.1f:", what, version));
        message(paste0(inputs[!found], collapse = "; "));
    }
    attr(df, "description") = description;

    return(df);
}

##### getPrecursors ####
#' @title Retrieve the precursors of mature miRNAs
#'
#' @description For a set of mature miRNA names, return the precursor (hairpin)
#' miRNAs they are processed from in a given miRBase version.
#'
#' @param this Object of class 'MiRNANameConverter'
#' @param miRNAs A character vector of mature miRNA names (case-insensitive)
#' @param version A single miRBase version (default: the current version, see
#' \code{currentVersion})
#'
#' @return A data frame with one row per link and the columns \code{input},
#' \code{mature}, \code{mimat} (mature accession), \code{precursor}, \code{mi}
#' (precursor accession), \code{version} and \code{source}. A mature miRNA
#' expressed from several loci (e.g. \code{hsa-let-7a-5p}) has one row per
#' precursor. An attribute 'description' holds a status message per input
#' (\code{"OK"} or the reason it was not found).
#'
#' @details
#' \code{source} tells where a link comes from: \code{"miRBase"} (miRBase
#' releases 6.0 to 22.0), \code{"gff3"} (releases 23 and 23.1, from the miRBase
#' genome annotation of 31 species) or \code{"derived"} (releases 23 and 23.1,
#' all other species: the mature sequence is contained in the precursor and the
#' names follow the miRBase naming scheme). For miRBase 22.1, which this
#' package treats as an alias of 22.0, the links of 22.0 are returned.
#'
#' @examples
#' nc = MiRNANameConverter() # Instance of class 'MiRNANameConverter'
#' getPrecursors(nc, c("hsa-let-7a-5p", "hsa-miR-107-3p"))
#'
#' @seealso \code{\link{getMatures}}
#' @importFrom DBI dbGetQuery
#' @author Stefan Haunsberger
#' @rdname getPrecursors
#' @export
setGeneric(
    name = "getPrecursors",
    def = function(this, miRNAs, version = currentVersion(this)) {
        standardGeneric("getPrecursors");
    }
)

#' @describeIn getPrecursors Method for retrieving the precursors of mature
#' miRNAs
setMethod(
    f = "getPrecursors",
    signature("MiRNANameConverter"),
    definition = function(this, miRNAs, version) {
        .precursorMatureLinks(this, miRNAs, version, from = "mimat");
    }
)

##### getMatures ####
#' @title Retrieve the mature miRNAs of precursors
#'
#' @description For a set of precursor (hairpin) miRNA names, return the mature
#' miRNAs processed from them in a given miRBase version.
#'
#' @param this Object of class 'MiRNANameConverter'
#' @param miRNAs A character vector of precursor miRNA names
#' (case-insensitive), such as \code{"hsa-mir-107"}
#' @param version A single miRBase version (default: the current version, see
#' \code{currentVersion})
#'
#' @return A data frame with one row per link and the columns \code{input},
#' \code{mature}, \code{mimat} (mature accession), \code{precursor}, \code{mi}
#' (precursor accession), \code{version} and \code{source}. A precursor with
#' two mature arms has two rows. An attribute 'description' holds a status
#' message per input (\code{"OK"} or the reason it was not found).
#'
#' @details
#' See \code{\link{getPrecursors}} for the meaning of \code{source} and the
#' handling of miRBase 22.1.
#'
#' @examples
#' nc = MiRNANameConverter() # Instance of class 'MiRNANameConverter'
#' getMatures(nc, c("hsa-mir-107", "hsa-let-7a-1"))
#'
#' @seealso \code{\link{getPrecursors}}
#' @importFrom DBI dbGetQuery
#' @author Stefan Haunsberger
#' @rdname getMatures
#' @export
setGeneric(
    name = "getMatures",
    def = function(this, miRNAs, version = currentVersion(this)) {
        standardGeneric("getMatures");
    }
)

#' @describeIn getMatures Method for retrieving the mature miRNAs of precursors
setMethod(
    f = "getMatures",
    signature("MiRNANameConverter"),
    definition = function(this, miRNAs, version) {
        .precursorMatureLinks(this, miRNAs, version, from = "mi");
    }
)
