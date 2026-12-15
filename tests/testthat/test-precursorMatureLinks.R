# Test functions getPrecursors and getMatures
#
# Author: Stefan Haunsberger
###############################################################################

require(miRNAmeConverter);

context("getPrecursors and getMatures");

nc = MiRNANameConverter();

cols = c("input", "mature", "mimat", "precursor", "mi", "version", "source");

test_that("getPrecursors returns every locus of a mature miRNA", {

    # hsa-let-7a-5p is expressed from three paralogous precursors
    r = getPrecursors(nc, "hsa-let-7a-5p");
    expect_equal(colnames(r), cols);
    expect_equal(r$precursor, c("hsa-let-7a-1", "hsa-let-7a-2", "hsa-let-7a-3"));
    expect_true(all(r$mimat == "MIMAT0000062"));
    expect_true(all(r$version == currentVersion(nc)));
    expect_true(all(r$source == "gff3"));

});

test_that("getMatures returns both arms of a precursor", {

    r = getMatures(nc, "hsa-mir-107");
    expect_equal(r$mature, c("hsa-miR-107-3p", "hsa-miR-107-5p"));
    expect_equal(r$mimat, c("MIMAT0000104", "MIMAT0050677"));
    expect_true(all(r$mi == "MI0000114"));

});

test_that("both directions agree with each other", {

    up = getPrecursors(nc, "hsa-miR-21-5p");
    down = getMatures(nc, up$precursor);
    expect_true("hsa-miR-21-5p" %in% down$mature);

});

test_that("matching is case-insensitive and keeps the input as given", {

    r = getPrecursors(nc, "HSA-MIR-107-3P");
    expect_equal(r$input, "HSA-MIR-107-3P");
    expect_equal(r$mature, "hsa-miR-107-3p");

});

test_that("unknown names are reported in the description attribute", {

    r = suppressMessages(getPrecursors(nc, c("hsa-miR-107-3p", "not-a-mirna")));
    d = attr(r, "description");
    expect_equal(d$information[d$input.miRNA == "hsa-miR-107-3p"], "OK");
    expect_match(d$information[d$input.miRNA == "not-a-mirna"], "Not listed");
    expect_message(getMatures(nc, "not-a-mirna"), "Not listed");
    # a mature name is not a precursor
    expect_equal(nrow(suppressMessages(getMatures(nc, "hsa-miR-107-3p"))), 0L);

});

test_that("older releases use the curated miRBase links", {

    r = getPrecursors(nc, "hsa-miR-107", version = 22.0);
    expect_equal(r$precursor, "hsa-mir-107");
    expect_equal(r$source, "miRBase");

});

test_that("22.1 returns the links of 22.0, relabelled", {

    r220 = getPrecursors(nc, "hsa-let-7a-5p", version = 22.0);
    r221 = getPrecursors(nc, "hsa-let-7a-5p", version = 22.1);
    expect_equal(r221$precursor, r220$precursor);
    expect_true(all(r221$version == 22.1));

});

test_that("species without miRBase genome annotation get derived links", {

    r = getPrecursors(nc, "cpi-miR-1a-3p");
    expect_gt(nrow(r), 0L);
    expect_true(all(r$source == "derived"));

});

test_that("invalid arguments fail clearly", {

    expect_error(getPrecursors(nc, 107), "should be 'character'");
    expect_error(getPrecursors(nc, "hsa-miR-107-3p", version = 99), "valid miRBase version");
    expect_error(getPrecursors(nc, "hsa-miR-107-3p", version = c(22, 23)), "valid miRBase version");

});

rm(nc);
