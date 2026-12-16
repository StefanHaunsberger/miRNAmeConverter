# Test function getExternalLinks
#
# Author: Stefan Haunsberger
###############################################################################

require(miRNAmeConverter);

context("getExternalLinks");

nc = MiRNANameConverter();

cols = c("input", "mature", "mimat", "precursor", "mi", "database", "xref",
         "version");

test_that("a mature miRNA gets the links of each of its precursors", {

    # hsa-let-7a-5p is expressed from three paralogous precursors
    r = getExternalLinks(nc, "hsa-let-7a-5p", databases = c("HGNC", "EntrezGene"));
    expect_equal(colnames(r), cols);
    expect_equal(r$precursor, rep(c("hsa-let-7a-1", "hsa-let-7a-2", "hsa-let-7a-3"),
                                  each = 2));
    expect_equal(r$database, rep(c("EntrezGene", "HGNC"), 3));
    expect_equal(r$xref, c("406881", "31476", "406882", "31477", "406883", "31478"));
    expect_true(all(r$mimat == "MIMAT0000062"));
    expect_true(all(r$version == 23.1));
    expect_equal(attr(r, "description")$information, "OK");

});

test_that("a precursor name with type = 'mi' returns all its links", {

    r = getExternalLinks(nc, "hsa-let-7a-1", type = "mi");
    expect_equal(colnames(r), cols);
    expect_equal(r$database, c("EntrezGene", "HGNC", "MirGeneDB", "RNAcentral", "Rfam"));
    expect_equal(r$xref, c("406881", "31476", "Hsa-Let-7-P2a1",
                           "URS00005EB5B7_9606", "RF00027"));
    expect_true(all(is.na(r$mature)) && all(is.na(r$mimat)));
    expect_true(all(r$mi == "MI0000060"));

});

test_that("the databases filter is case-insensitive and checked", {

    r = getExternalLinks(nc, "hsa-miR-21-5p", databases = c("reactome", "HGNC"));
    expect_equal(r$database, c("HGNC", "Reactome"));
    expect_equal(r$xref, c("31586", "R-HSA-5432789"));
    expect_error(getExternalLinks(nc, "hsa-miR-21-5p", databases = "GeneCards"),
                 "Unknown database.*Available: EntrezGene");
    expect_error(getExternalLinks(nc, "hsa-miR-21-5p", databases = 1),
                 "'databases' must be NULL");

});

test_that("invalid input is rejected", {

    expect_error(getExternalLinks(nc, 21), "should be 'character'");
    expect_error(getExternalLinks(nc, "hsa-miR-21-5p", type = "hairpin"));

});

test_that("the description tells the other type and old names apart", {

    r = suppressMessages(getExternalLinks(nc, c("hsa-mir-21", "hsa-miR-21",
                                                "hsa-miR-21-5p", "xyz")));
    d = attr(r, "description");
    expect_equal(d$input.miRNA, c("hsa-mir-21", "hsa-miR-21", "hsa-miR-21-5p", "xyz"));
    expect_equal(d$information[3], "OK");
    expect_true(all(grepl("^Not listed as a mature miRNA in miRBase 23.1. Try type = \"mi\"",
                          d$information[-3])));
    expect_true(all(r$input == "hsa-miR-21-5p"));
    expect_message(getExternalLinks(nc, "xyz"), "Not listed as a mature miRNA");

    r = getExternalLinks(nc, "hsa-mir-21", type = "mi");
    expect_true(nrow(r) > 0);

});

test_that("a name that exists but has no links is reported as such", {

    r = getExternalLinks(nc, "hsa-mir-9718", type = "mi");
    expect_equal(nrow(r), 0L);
    expect_equal(attr(r, "description")$information,
                 "No links to external databases in miRBase 23.1.");
    r = getExternalLinks(nc, "hsa-mir-21", type = "mi", databases = "Rfam");
    expect_equal(attr(r, "description")$information,
                 "No links to Rfam in miRBase 23.1.");

});

test_that("no match gives an empty data frame with all columns", {

    r = suppressMessages(getExternalLinks(nc, "xyz", type = "mi"));
    expect_equal(nrow(r), 0L);
    expect_equal(colnames(r), cols);
    expect_true(is.character(r$xref) && is.numeric(r$version));

});

test_that("duplicated and mixed-case inputs are collapsed", {

    r = getExternalLinks(nc, c("hsa-miR-21-5p", "hsa-miR-21-5p", "HSA-MIR-21-5P"),
                         databases = "HGNC");
    expect_equal(nrow(r), 1L);
    expect_equal(r$input, "hsa-miR-21-5p");
    expect_equal(r$mature, "hsa-miR-21-5p");

});
