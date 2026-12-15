# Test function getMirnasForMirbaseVersion
#
# Author: Stefan Haunsberger
###############################################################################

require(miRNAmeConverter);

context("getMirnasForMirbaseVersion");

nc = MiRNANameConverter();

test_that("22.1 returns the 22.0 entries, labelled 22.1", {

    # miRBase 22.1 is an alias of 22.0 in miRBaseVersions.db
    r220 = suppressMessages(getMirnasForMirbaseVersion(nc, version = 22.0,
                                                       addLatestVersion = FALSE));
    r221 = suppressMessages(getMirnasForMirbaseVersion(nc, version = 22.1,
                                                       addLatestVersion = FALSE));
    expect_gt(nrow(r221), 0L);
    expect_true("v22.1" %in% colnames(r221));
    expect_equal(r221$accession, r220$accession);
    expect_equal(r221$v22.1, r220$v22);

});

test_that("22.1 is kept next to the latest version", {

    r = suppressMessages(getMirnasForMirbaseVersion(nc, version = 22.1));
    expect_true(all(c("v22.1", "v23.1") %in% colnames(r)));

});

test_that("22.0 and 22.1 can be requested together", {

    r = suppressMessages(getMirnasForMirbaseVersion(nc, version = c(22.0, 22.1),
                                                    addLatestVersion = FALSE));
    expect_equal(r$v22, r$v22.1);

});

test_that("precursors work for 22.1 too", {

    r = suppressMessages(getMirnasForMirbaseVersion(nc, version = 22.1, type = "mi",
                                                    addLatestVersion = FALSE));
    expect_true("hsa-mir-107" %in% r$v22.1);

});

test_that("no matching entries gives an empty result, not an error", {

    expect_message(r <- getMirnasForMirbaseVersion(nc, version = 23.1, species = "xxx",
                                                   addLatestVersion = FALSE),
                   "No mimat entries");
    expect_equal(nrow(r), 0L);

});

rm(nc);
