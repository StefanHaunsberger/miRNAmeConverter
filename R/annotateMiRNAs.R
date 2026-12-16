##### Annotate miRNAs: one enriched row per input ####
##
## annotateMiRNAs resolves each input (a name from any release, or an
## accession) to one accession of the current release and adds the current
## name, sequence, the precursors (or matures), the link provenance and the
## external IDs of mi_xref. All queries are keyed by accession; names are
## matched once, in .resolveNames. translateMiRNAName is not used: it returns
## one row per MIMAT, not per input (see PLAN-annotate.md).

## Pick, per upper-cased name, the accession that carried the name in the
## most recent release. 'rows' has columns accession, name, last.
.pickAccession = function(key, rows) {
    rows = rows[toupper(rows$name) == key, , drop = FALSE];
    if (nrow(rows) == 0L) {
        return(list(status = "none"));
    }
    rows = rows[order(-rows$last, rows$accession, method = "radix"), ,
                drop = FALSE];
    accs = unique(rows$accession);
    top = rows$accession[rows$last == rows$last[1]];
    if (length(unique(top)) > 1L) {
        return(list(status = "ambiguous", accessions = unique(top),
                    last = rows$last[1]));
    }
    older = rows[rows$accession != rows$accession[1], , drop = FALSE];
    list(status = "found", accession = rows$accession[1],
            spelling = rows$name[1], last = rows$last[1],
            older = if (nrow(older)) older[1, ] else NULL);
}

## Resolve upper-cased keys (names or accessions) of one table to accessions.
## Returns a data frame: key, accession, spelling, last, note, status.
.resolveNames = function(con, keys, table, current, translate) {
    accPattern = if (table == "mimat") "^MIMAT[0-9]+$" else "^MI[0-9]+$";
    isAcc = grepl(accPattern, keys);
    where = if (translate) "" else sprintf(" AND version = %.1f", current);
    rows = data.frame(accession = character(), name = character(),
                        last = numeric());
    inList = function(x) paste(x, collapse = "\", \"");
    if (any(!isAcc)) {
        rows = DBI::dbGetQuery(con, sprintf(paste(
            "SELECT accession, name, MAX(version) AS last FROM %s",
            "WHERE UPPER(name) IN (\"%s\")%s GROUP BY accession, name"),
            table, inList(keys[!isAcc]), where));
    }
    byAcc = DBI::dbGetQuery(con, sprintf(paste(
        "SELECT accession, name, MAX(version) AS last FROM %s",
        "WHERE accession IN (\"%s\")%s GROUP BY accession, name"),
        table, inList(keys[isAcc]), where));
    res = lapply(seq_along(keys), function(i) {
        if (!isAcc[i]) {
            return(.pickAccession(keys[i], rows));
        }
        r = byAcc[byAcc$accession == keys[i], , drop = FALSE];
        if (nrow(r) == 0L) {
            return(list(status = "none"));
        }
        r = r[order(-r$last), , drop = FALSE];
        list(status = "found", accession = keys[i], spelling = r$name[1],
                last = r$last[1]);
    });
    data.frame(
        key = keys,
        status = vapply(res, `[[`, character(1), "status"),
        accession = vapply(res, function(x)
            if (is.null(x[["accession"]])) NA_character_ else x[["accession"]],
            character(1)),
        spelling = vapply(res, function(x)
            if (is.null(x$spelling)) NA_character_ else x$spelling,
            character(1)),
        last = vapply(res, function(x)
            if (is.null(x$last)) NA_real_ else x$last, numeric(1)),
        isAccession = isAcc,
        older = vapply(res, function(x) if (is.null(x$older))
            NA_character_ else sprintf("%s until miRBase %2.1f",
                                        x$older$accession, x$older$last),
            character(1)),
        candidates = vapply(res, function(x) if (is.null(x$accessions))
            NA_character_ else paste(x$accessions, collapse = ", "),
            character(1)),
        stringsAsFactors = FALSE);
}

## "OK" -> "OK." before a further sentence; other texts end with a stop.
.withStop = function(msg) ifelse(grepl("\\.$", msg), msg, paste0(msg, "."));

## Status text per resolved key (see the description attribute).
.annotateStatus = function(r, current, translate, type, cur) {
    what = if (type == "mimat") "mature miRNA" else "precursor";
    other = if (type == "mimat") "MI" else "MIMAT";
    vapply(seq_len(nrow(r)), function(i) {
        x = r[i, ];
        if (x$status == "none") {
            if (grepl(sprintf("^%s[0-9]+$", other), x$key)) {
                return(sprintf("This is not a %s accession; try type = \"%s\".",
                                what, if (type == "mimat") "mi" else "mimat"));
            }
            return(if (translate)
                "This name is not listed in any miRBase version." else
                sprintf("This name is not listed in miRBase version %2.1f.",
                        current));
        }
        if (x$status == "ambiguous") {
            return(sprintf(paste0(
                "This name is used for several accessions in miRBase ",
                "%2.1f (%s); give the accession instead."),
                x$last, x$candidates));
        }
        curName = cur$name[match(x$accession, cur$accession)];
        if (is.na(curName)) {
            return(sprintf(paste0("%s is not listed in the current miRBase ",
                                    "version %2.1f (last in %2.1f as '%s')."),
                            x$accession, current, x$last, x$spelling));
        }
        msg = if (x$isAccession || toupper(curName) == x$key) "OK" else
            sprintf("Translated from '%s' (last used in miRBase %2.1f).",
                    x$spelling, x$last);
        if (!is.na(x$older)) {
            msg = sprintf("%s The name was also used for %s.",
                            .withStop(msg), x$older);
        }
        msg;
    }, character(1));
}

## Collapse partner rows (one per link) to one ;-joined string per key
## accession; partners sorted by name. Returns a list of named vectors.
.collapsePartners = function(links, keys, cols) {
    links = links[order(links$key, links$name, method = "radix"), ,
                    drop = FALSE];
    groups = split(seq_len(nrow(links)), links$key);
    lapply(stats::setNames(cols, cols), function(col) {
        v = vapply(groups, function(g) paste(links[[col]][g], collapse = ";"),
                    character(1));
        unname(v[keys]);
    });
}

## External IDs per key accession and database (A5: unique IDs, ordered by
## precursor name, then ID). 'pairs': key, mi, miName (one row per
## precursor of a key).
.collapseXrefs = function(con, pairs, keys, databases) {
    links = pairs;
    xr = DBI::dbGetQuery(con, sprintf(paste(
        "SELECT accession_mi AS mi, database, xref FROM mi_xref",
        "WHERE accession_mi IN (\"%s\") AND database IN (\"%s\")"),
        paste(unique(links$mi), collapse = "\", \""),
        paste(databases, collapse = "\", \"")));
    links = links[order(links$key, links$miName, method = "radix"), ,
                    drop = FALSE];
    links$rank = seq_len(nrow(links));
    m = merge(links[, c("key", "mi", "rank")], xr, by = "mi");
    m = m[order(m$rank, m$xref, method = "radix"), , drop = FALSE];
    lapply(stats::setNames(databases, databases), function(db) {
        d = m[m$database == db, , drop = FALSE];
        v = vapply(split(d$xref, d$key), function(x)
            paste(unique(x), collapse = ";"), character(1));
        unname(v[keys]);
    });
}

.annotateMiRNAs = function(this, miRNAs, type, translate, databases,
                            sequences) {
    if (!is.character(miRNAs)) {
        stop(sprintf("Class of miRNAs ('%s') should be 'character'.",
                        class(miRNAs)[1]));
    }
    if (!is.logical(translate) || length(translate) != 1L || is.na(translate) ||
        !is.logical(sequences) || length(sequences) != 1L || is.na(sequences)) {
        stop("'translate' and 'sequences' must be TRUE or FALSE.");
    }
    con = this@.dbconn;
    xr = .xrefDatabases(con, databases);
    current = this@.currentVersion;
    if (!isTRUE(all.equal(xr$release, current))) {
        message(sprintf("Links to external databases are from miRBase %2.1f.",
                        xr$release));
    }
    keysIn = toupper(.check(miRNAs));
    given = !is.na(miRNAs) & nzchar(trimws(miRNAs));
    keys = unique(keysIn[given]);
    table = if (type == "mimat") "mimat" else "mi";
    dataCur = .dataVersion(current);

    r = .resolveNames(con, keys, table, dataCur, translate);
    cur = DBI::dbGetQuery(con, sprintf(paste(
        "SELECT accession, name, sequence FROM %s",
        "WHERE version = %.1f AND accession IN (\"%s\")"), table, dataCur,
        paste(stats::na.omit(r$accession), collapse = "\", \"")));
    r$information = .annotateStatus(r, current, translate, type, cur);
    ok = !is.na(match(r$accession, cur$accession));
    accs = unique(r$accession[ok]);

    perAcc = .annotatePerAccession(con, accs, cur, type, dataCur,
        xr$databases);
    .annotateAssemble(miRNAs, keysIn, given, r, perAcc, type, sequences,
                        xr$databases, current);
}

## One row per resolved accession: own name and sequence, the ;-joined
## partners and their sources, and the external IDs.
.annotatePerAccession = function(con, accs, cur, type, dataCur, databases) {
    table = if (type == "mimat") "mimat" else "mi";
    partner = if (type == "mimat") "mi" else "mimat";
    links = .annotateLinks(con, accs, type, dataCur);
    p = .collapsePartners(links, accs, c("acc", "name", "sequence", "source"));
    pairs = if (type == "mimat") {
        links[, c("key", "mi", "miName")];
    } else {
        data.frame(key = accs, mi = accs,
                    miName = cur$name[match(accs, cur$accession)],
                    stringsAsFactors = FALSE);
    }
    x = .collapseXrefs(con, pairs, accs, databases);

    perAcc = data.frame(acc = accs, stringsAsFactors = FALSE);
    perAcc[[table]] = accs;
    perAcc[[if (type == "mimat") "mature" else "precursor"]] =
        cur$name[match(accs, cur$accession)];
    perAcc$own.sequence = cur$sequence[match(accs, cur$accession)];
    perAcc[[partner]] = p$acc;
    perAcc$partner.name = p$name;
    perAcc$partner.sequence = p$sequence;
    perAcc$source = p$source;
    for (db in databases) perAcc[[db]] = x[[db]];

    perAcc;
}

## mi2mimat links of the key accessions with the partner's name and sequence.
.annotateLinks = function(con, accs, type, dataCur) {
    if (type == "mimat") {
        sql = paste(
            "SELECT l.accession_mimat AS key, l.accession_mi AS acc,",
            "h.name AS name, h.sequence AS sequence, l.source AS source",
            "FROM mi2mimat l JOIN mi h ON h.accession = l.accession_mi",
            "AND h.version = l.version WHERE l.version = %.1f",
            "AND l.accession_mimat IN (\"%s\")");
    } else {
        sql = paste(
            "SELECT l.accession_mi AS key, l.accession_mimat AS acc,",
            "m.name AS name, m.sequence AS sequence, l.source AS source",
            "FROM mi2mimat l JOIN mimat m ON m.accession = l.accession_mimat",
            "AND m.version = l.version WHERE l.version = %.1f",
            "AND l.accession_mi IN (\"%s\")");
    }
    links = DBI::dbGetQuery(con, sprintf(sql, dataCur,
                                            paste(accs, collapse = "\", \"")));
    links$mi = links$acc;
    links$miName = links$name;
    links;
}

## Expand the per-accession table to one row per input element.
.annotateAssemble = function(miRNAs, keysIn, given, r, perAcc, type,
                                sequences, databases, current) {
    acc = r$accession[match(keysIn, r$key)];
    acc[!given] = NA_character_;
    row = match(acc, perAcc$acc);
    get = function(col) as.character(perAcc[[col]][row]);
    if (type == "mimat") {
        out = data.frame(input = miRNAs, mimat = get("mimat"),
                            mature = get("mature"),
                            mature.sequence = get("own.sequence"),
                            mi = get("mi"), precursor = get("partner.name"),
                            precursor.sequence = get("partner.sequence"),
                            stringsAsFactors = FALSE);
    } else {
        out = data.frame(input = miRNAs, mi = get("mi"),
                            precursor = get("precursor"),
                            precursor.sequence = get("own.sequence"),
                            mimat = get("mimat"), mature = get("partner.name"),
                            mature.sequence = get("partner.sequence"),
                            stringsAsFactors = FALSE);
    }
    if (!sequences) {
        out$mature.sequence = NULL;
        out$precursor.sequence = NULL;
    }
    out$source = get("source");
    for (db in databases) out[[db]] = get(db);
    out$version = rep(current, length(row));
    out$version[is.na(row)] = NA_real_;
    rownames(out) = NULL;

    info = r$information[match(keysIn, r$key)];
    info[!given] = "No name given.";
    if (type == "mi") {
        none = !is.na(row) & is.na(out$mimat);
        info[none] = paste(.withStop(info[none]), sprintf(
            "This precursor has no mature miRNA in miRBase %2.1f.", current));
    }
    attr(out, "description") = data.frame(input.miRNA = miRNAs,
                                            information = info,
                                            stringsAsFactors = FALSE);
    unresolved = sum(is.na(row));
    if (unresolved > 0L) {
        message(sprintf(paste0("%d of %d input(s) could not be annotated; ",
                                "see attr(, \"description\")."),
                        unresolved, length(miRNAs)));
    }
    out;
}

##### annotateMiRNAs ####
#' @title Annotate miRNAs with names, sequences, precursors and external IDs
#'
#' @description For a set of miRNA names (from any miRBase release) or
#' accessions, return one row per input with the accession and name in the
#' current miRBase release, the sequence, the precursors (or mature miRNAs)
#' and the identifiers in external databases.
#'
#' @param this Object of class 'MiRNANameConverter'
#' @param miRNAs A character vector of miRNA names (case-insensitive) or
#' accessions: mature names or \code{MIMAT} accessions for
#' \code{type = "mimat"}, precursor names or \code{MI} accessions for
#' \code{type = "mi"}
#' @param type \code{"mimat"} (default) for mature miRNAs or \code{"mi"} for
#' precursor (hairpin) miRNAs
#' @param translate \code{TRUE} (default) to accept names from any miRBase
#' release and translate them to the current one; \code{FALSE} to accept
#' current names only
#' @param databases \code{NULL} (default) for all databases, or a character
#' vector of database names (case-insensitive), such as
#' \code{c("HGNC", "EntrezGene")}
#' @param sequences \code{TRUE} (default) to include the mature and precursor
#' sequences
#'
#' @return A data frame with one row per element of \code{miRNAs}, in the same
#' order, so that it can be bound to the input with \code{cbind}. For
#' \code{type = "mimat"} the columns are \code{input}, \code{mimat},
#' \code{mature} (current name), \code{mature.sequence}, \code{mi},
#' \code{precursor}, \code{precursor.sequence}, \code{source}, one column per
#' database and \code{version}. For \code{type = "mi"} they are \code{input},
#' \code{mi}, \code{precursor}, \code{precursor.sequence}, \code{mimat},
#' \code{mature}, \code{mature.sequence}, \code{source}, the databases and
#' \code{version}. Inputs that could not be annotated have \code{NA} in every
#' column but \code{input}. An attribute 'description' holds a status message
#' per input element: \code{"OK"}, the old name and release a name was
#' translated from, or why it could not be annotated.
#'
#' @details
#' A mature miRNA from several loci, or a precursor with two arms, has several
#' partners. They are joined with \code{";"} in one cell, sorted by name, and
#' \code{mi}, \code{precursor}, \code{precursor.sequence} and \code{source}
#' (or \code{mimat}, \code{mature}, \code{mature.sequence} and \code{source})
#' list them in the same order. \code{source} says where each
#' mature-precursor link comes from (see \code{\link{getPrecursors}}).
#'
#' A database cell holds the unique identifiers of all partner precursors,
#' joined with \code{";"} and ordered by precursor, but not aligned with the
#' \code{mi} column, because one precursor can have several identifiers. Use
#' \code{\link{getExternalLinks}} for the exact pairs. The identifiers are as
#' miRBase publishes them (HGNC and MGI identifiers are bare numbers) and
#' come from the latest release only. \code{NA} means no link.
#'
#' Names are matched ignoring case. Old mature names often look like today's
#' precursor names (\code{hsa-miR-21} was the mature name until release 17),
#' so \code{type} decides how a name such as \code{"hsa-mir-21"} is read. A
#' name that belonged to different accessions in different releases is
#' resolved to the accession that carried it most recently, and the
#' description says so. A name carried by two accessions in the same release
#' cannot be resolved; give the accession instead. This differs from
#' \code{\link{translateMiRNAName}}, which leaves such names out.
#'
#' @examples
#' nc = MiRNANameConverter() # Instance of class 'MiRNANameConverter'
#' annotateMiRNAs(nc, c("hsa-miR-213", "hsa-let-7a-5p"),
#'                databases = c("HGNC", "EntrezGene"), sequences = FALSE)
#' annotateMiRNAs(nc, "hsa-mir-107", type = "mi")
#'
#' @seealso \code{\link{translateMiRNAName}}, \code{\link{getPrecursors}},
#' \code{\link{getExternalLinks}}
#' @importFrom DBI dbGetQuery
#' @importFrom stats setNames na.omit
#' @author Stefan Haunsberger
#' @rdname annotateMiRNAs
#' @export
setGeneric(
    name = "annotateMiRNAs",
    def = function(this, miRNAs, type = c("mimat", "mi"), translate = TRUE,
                    databases = NULL, sequences = TRUE) {
        standardGeneric("annotateMiRNAs");
    }
)

#' @describeIn annotateMiRNAs Method for annotating miRNAs
setMethod(
    f = "annotateMiRNAs",
    signature("MiRNANameConverter"),
    definition = function(this, miRNAs, type, translate, databases,
                            sequences) {
        type = match.arg(type, c("mimat", "mi"));
        .annotateMiRNAs(this, miRNAs, type, translate, databases, sequences);
    }
)
