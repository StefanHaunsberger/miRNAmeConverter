##### Links to external databases ####
##
## miRBaseVersions.db stores, for the latest release only, the links that
## miRBase publishes from precursors (MI) to other databases, in the table
## `mi_xref` (accession_mi, database, xref, version). Mature miRNAs reach them
## through their precursors in `mi2mimat`. Links are always joined by
## accession: `mi_xref` keeps links of hairpins retired before its release,
## and some of their names now belong to other hairpins.

## Release and database names of mi_xref, and the validated 'databases'
## argument (NULL = all, else matched case-insensitively). Shared by
## getExternalLinks and annotateMiRNAs.
.xrefDatabases = function(con, databases) {
    if (!DBI::dbExistsTable(con, "mi_xref")) {
        stop("The installed miRBaseVersions.db has no links to external ",
                "databases (table 'mi_xref'); version 1.5.0 or later is needed.");
    }
    release = DBI::dbGetQuery(con,
        "SELECT DISTINCT version FROM mi_xref")$version;
    if (length(release) != 1L) {
        stop("Table 'mi_xref' should hold the links of exactly one ",
                "miRBase release.");
    }
    available = DBI::dbGetQuery(con,
        "SELECT DISTINCT database FROM mi_xref ORDER BY database")$database;
    if (is.null(databases)) {
        databases = available;
    } else {
        if (!is.character(databases) || length(databases) == 0L) {
            stop("'databases' must be NULL or a character vector of ",
                    "database names.");
        }
        idx = match(toupper(databases), toupper(available));
        if (anyNA(idx)) {
            stop(sprintf("Unknown database(s): %s. Available: %s.",
                            paste(databases[is.na(idx)], collapse = ", "),
                            paste(available, collapse = ", ")));
        }
        databases = unique(available[idx]);
    }
    list(release = release, available = available, databases = databases);
}

.externalLinks = function(this, miRNAs, type, databases) {

    if (!is.character(miRNAs)) {
        stop(sprintf("Class of miRNAs ('%s') should be 'character'.",
                        class(miRNAs)[1]));
    }
    con = this@.dbconn;
    xr = .xrefDatabases(con, databases);
    release = xr$release;
    available = xr$available;
    databases = xr$databases;

    inputs = unique(.check(miRNAs));
    inputs = inputs[!is.na(inputs) & nzchar(inputs)];
    rel = sprintf("%.1f", release);
    inList = paste(toupper(inputs), collapse = "\", \"");
    dbList = paste(databases, collapse = "\", \"");

    ## Three simple queries, merged in R: LEFT JOINs over these unindexed
    ## tables are several times slower. The mature query starts from
    ## mi2mimat, as in getPrecursors: starting from mimat made it grow
    ## steeply with the number of names (16 s for 300).
    if (type == "mimat") {
        names = DBI::dbGetQuery(con, sprintf(
            "SELECT name FROM mimat WHERE version = %s AND UPPER(name) IN (\"%s\")",
            rel, inList))$name;
        hits = DBI::dbGetQuery(con, sprintf(
            "SELECT m.name AS mature, m.accession AS mimat,
                    h.name AS precursor, h.accession AS mi
                FROM mi2mimat l
                JOIN mimat m ON m.accession = l.accession_mimat AND m.version = l.version
                JOIN mi h ON h.accession = l.accession_mi AND h.version = l.version
                WHERE l.version = %s AND UPPER(m.name) IN (\"%s\")",
            rel, inList));
    } else {
        hits = DBI::dbGetQuery(con, sprintf(
            "SELECT NULL AS mature, NULL AS mimat, name AS precursor, accession AS mi
                FROM mi WHERE version = %s AND UPPER(name) IN (\"%s\")",
            rel, inList));
        names = hits$precursor;
    }
    for (col in c("mature", "mimat", "precursor", "mi")) {
        hits[[col]] = as.character(hits[[col]]);
    }
    xref = DBI::dbGetQuery(con, sprintf(
        "SELECT accession_mi AS mi, database, xref FROM mi_xref
            WHERE accession_mi IN (\"%s\") AND database IN (\"%s\")",
        paste(unique(hits$mi), collapse = "\", \""), dbList));
    df = merge(hits, xref, by = "mi");

    key = if (type == "mimat") df$mature else df$precursor;
    found = toupper(inputs) %in% toupper(names);
    linked = toupper(inputs) %in% toupper(key);

    df$input = inputs[match(toupper(key), toupper(inputs))];
    df$version = rep(release, nrow(df));
    df = df[order(match(df$input, inputs), df$mature, df$precursor,
                    df$database, df$xref, method = "radix"),
            c("input", "mature", "mimat", "precursor", "mi", "database",
                "xref", "version"), drop = FALSE];
    rownames(df) = NULL;

    what = if (type == "mimat") "mature miRNA" else "precursor (hairpin)";
    other = if (type == "mimat") "mi" else "mimat";
    notFound = sprintf(paste0(
        "Not listed as a %s in miRBase %2.1f. Try type = \"%s\", or ",
        "translateMiRNAName() for a name from an older release."),
        what, release, other);
    noLinks = sprintf("No links to %s in miRBase %2.1f.",
                        if (length(databases) == length(available))
                            "external databases"
                        else paste(databases, collapse = ", "),
                        release);
    description = data.frame(
        input.miRNA = inputs,
        information = ifelse(linked, "OK", ifelse(found, noLinks, notFound)),
        stringsAsFactors = FALSE);
    if (any(!found)) {
        message(sprintf("\tNot listed as a %s in miRBase %2.1f:", what, release));
        message(paste0(inputs[!found], collapse = "; "));
    }
    attr(df, "description") = description;

    return(df);
}

##### getExternalLinks ####
#' @title Retrieve links of miRNAs to external databases
#'
#' @description For a set of mature or precursor miRNA names, return the
#' identifiers miRBase links them to in other databases (EntrezGene, HGNC,
#' MGI, MirGeneDB, Reactome, RNAcentral and Rfam).
#'
#' @param this Object of class 'MiRNANameConverter'
#' @param miRNAs A character vector of miRNA names (case-insensitive): mature
#' names such as \code{"hsa-let-7a-5p"} for \code{type = "mimat"}, precursor
#' names such as \code{"hsa-mir-21"} for \code{type = "mi"}
#' @param type \code{"mimat"} (default) for mature names or \code{"mi"} for
#' precursor (hairpin) names
#' @param databases \code{NULL} (default) for all databases, or a character
#' vector of database names (case-insensitive), such as
#' \code{c("HGNC", "EntrezGene")}
#'
#' @return A data frame with one row per link and the columns \code{input},
#' \code{mature}, \code{mimat} (mature accession; both \code{NA} for
#' \code{type = "mi"}), \code{precursor}, \code{mi} (precursor accession),
#' \code{database}, \code{xref} (the identifier in that database) and
#' \code{version} (the miRBase release of the links). A mature miRNA
#' expressed from several loci gets the links of each precursor. An attribute
#' 'description' holds a status message per input: \code{"OK"}, no links in
#' the requested databases, or not found.
#'
#' @details
#' miRBase publishes these links for precursors only, in the file
#' \code{id_mapping.tsv}, and miRBaseVersions.db stores them for the latest
#' release only. Names are therefore looked up in that release (see the
#' \code{version} column), not in older ones: translate older names first with
#' \code{\link{translateMiRNAName}}. Mature miRNAs are mapped to their
#' precursors as in \code{\link{getPrecursors}}; for species without a miRBase
#' genome annotation these links are derived (\code{source = "derived"}).
#'
#' The identifiers are as miRBase publishes them: HGNC and MGI identifiers are
#' bare numbers (\code{"31476"}, not \code{"HGNC:31476"}). Coverage is
#' partial: about half of the precursors have links, most of them to
#' MirGeneDB and EntrezGene.
#'
#' @examples
#' nc = MiRNANameConverter() # Instance of class 'MiRNANameConverter'
#' getExternalLinks(nc, "hsa-let-7a-5p", databases = c("HGNC", "EntrezGene"))
#' getExternalLinks(nc, "hsa-mir-21", type = "mi")
#'
#' @seealso \code{\link{getPrecursors}}, \code{\link{translateMiRNAName}}
#' @importFrom DBI dbGetQuery dbExistsTable
#' @author Stefan Haunsberger
#' @rdname getExternalLinks
#' @export
setGeneric(
    name = "getExternalLinks",
    def = function(this, miRNAs, type = c("mimat", "mi"), databases = NULL) {
        standardGeneric("getExternalLinks");
    }
)

#' @describeIn getExternalLinks Method for retrieving links of miRNAs to
#' external databases
setMethod(
    f = "getExternalLinks",
    signature("MiRNANameConverter"),
    definition = function(this, miRNAs, type, databases) {
        type = match.arg(type, c("mimat", "mi"));
        .externalLinks(this, miRNAs, type, databases);
    }
)
