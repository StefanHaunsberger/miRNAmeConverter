# Test function annotateMiRNAs
#
# Author: Stefan Haunsberger
###############################################################################

require(miRNAmeConverter);

context("annotateMiRNAs");

nc = MiRNANameConverter();

dbs = c("EntrezGene", "HGNC", "MGI", "MirGeneDB", "RNAcentral", "Reactome",
        "Rfam");
colsMimat = c("input", "mimat", "mature", "mature.sequence", "mi", "precursor",
              "precursor.sequence", "source", dbs, "version");
colsMi = c("input", "mi", "precursor", "precursor.sequence", "mimat", "mature",
           "mature.sequence", "source", dbs, "version");
info = function(r) attr(r, "description")$information;

test_that("an old mature name is translated and annotated", {

    r = annotateMiRNAs(nc, "hsa-miR-213");
    expect_equal(colnames(r), colsMimat);
    expect_equal(r$mimat, "MIMAT0000270");
    expect_equal(r$mature, "hsa-miR-181a-3p");
    expect_equal(r$mature.sequence, "ACCAUCGACCGUUGAUUGUACC");
    expect_equal(r$mi, "MI0000289");
    expect_equal(r$precursor, "hsa-mir-181a-1");
    expect_equal(r$source, "gff3");
    expect_equal(r$EntrezGene, "406995");
    expect_equal(r$HGNC, "31590");
    expect_true(is.na(r$MGI));
    expect_equal(r$version, 23.1);
    expect_equal(info(r),
                 "Translated from 'hsa-miR-213' (last used in miRBase 8.0).");

});

test_that("a mature from several loci lists its precursors in one cell", {

    r = annotateMiRNAs(nc, "hsa-let-7a-5p", databases = "EntrezGene");
    expect_equal(r$mi, "MI0000060;MI0000061;MI0000062");
    expect_equal(r$precursor, "hsa-let-7a-1;hsa-let-7a-2;hsa-let-7a-3");
    expect_equal(r$source, "gff3;gff3;gff3");
    expect_equal(r$EntrezGene, "406881;406882;406883");
    expect_equal(lengths(strsplit(r$precursor.sequence, ";")), 3L);
    expect_equal(info(r), "OK");

});

test_that("type = 'mi' annotates precursors", {

    r = annotateMiRNAs(nc, c("hsa-mir-107", "ptr-mir-1233-3", "dre-mir-204-3"),
                       type = "mi", databases = c("HGNC", "EntrezGene"));
    expect_equal(colnames(r), c(colsMi[1:8], "HGNC", "EntrezGene", "version"));
    expect_equal(r$mi, c("MI0000114", "MI0008436", "MI0039516"));
    expect_equal(r$mature[1], "hsa-miR-107-3p;hsa-miR-107-5p");
    expect_equal(r$mimat[1], "MIMAT0000104;MIMAT0050677");
    expect_equal(r$HGNC[1], "31496");
    # a hairpin without matures keeps its external IDs
    expect_true(is.na(r$mature[2]));
    expect_equal(r$EntrezGene[2], "100316310");
    expect_equal(info(r)[2],
                 "OK. This precursor has no mature miRNA in miRBase 23.1.");
    # a name reused by another hairpin resolves to its current holder
    expect_equal(info(r)[3],
                 paste("OK. The name was also used for MI0002043",
                       "until miRBase 15.0."));

});

test_that("there is exactly one row per input element, in input order", {

    x = c("hsa-mir-21", "xyz", "hsa-miR-21", NA, "HSA-MIR-21", "",
          "hsa-miR-21");
    r = suppressMessages(annotateMiRNAs(nc, x));
    expect_equal(nrow(r), length(x));
    expect_equal(r$input, x);
    expect_equal(r$mimat[c(1, 3, 5, 7)], rep("MIMAT0000076", 4));
    expect_true(all(is.na(r$mimat[c(2, 4, 6)])));
    expect_true(all(is.na(r$version[c(2, 4, 6)])));
    expect_equal(info(r)[c(2, 4, 6)],
                 c("This name is not listed in any miRBase version.",
                   "No name given.", "No name given."));
    expect_message(annotateMiRNAs(nc, x), "3 of 7 input\\(s\\) could not");

});

test_that("ambiguous names resolve to their most recent holder", {

    # hsa-miR-499a-5p also named MIMAT0019897 until release 17
    r = annotateMiRNAs(nc, "hsa-miR-499a-5p");
    expect_equal(r$mimat, "MIMAT0002870");
    expect_equal(info(r),
                 paste("OK. The name was also used for MIMAT0019897",
                       "until miRBase 17.0."));
    # two MIMATs carry this name in 23.1 itself
    r = suppressMessages(annotateMiRNAs(nc, "cfa-miR-7-5p"));
    expect_true(is.na(r$mimat));
    expect_match(info(r), paste("several accessions in miRBase 23.1",
                                "\\(MIMAT0006634, MIMAT0060782\\)"));
    # a name that exists in two spellings (translateMiRNAName fails here)
    r = annotateMiRNAs(nc, "osa-miR390");
    expect_equal(r$mimat, "MIMAT0001588");

});

test_that("accessions are accepted as input", {

    r = annotateMiRNAs(nc, c("MIMAT0000076", "mimat0000062"));
    expect_equal(r$mature, c("hsa-miR-21-5p", "hsa-let-7a-5p"));
    expect_equal(info(r), c("OK", "OK"));
    r = annotateMiRNAs(nc, "MI0000060", type = "mi");
    expect_equal(r$precursor, "hsa-let-7a-1");
    r = suppressMessages(annotateMiRNAs(nc, "MI0000077"));
    expect_equal(info(r), paste("This is not a mature miRNA accession;",
                                "try type = \"mi\"."));

});

test_that("a name dropped from the current release is reported", {

    r = suppressMessages(annotateMiRNAs(nc, "hsa-miR-128b"));
    expect_true(is.na(r$mimat));
    expect_equal(info(r), paste("MIMAT0000676 is not listed in the current",
                                "miRBase version 23.1 (last in 10.0 as",
                                "'hsa-miR-128b')."));

});

test_that("translate = FALSE accepts current names only", {

    r = suppressMessages(annotateMiRNAs(nc, c("hsa-miR-213", "hsa-miR-181a-3p"),
                                        translate = FALSE));
    expect_true(is.na(r$mimat[1]));
    expect_equal(r$mimat[2], "MIMAT0000270");
    expect_equal(info(r)[1],
                 "This name is not listed in miRBase version 23.1.");

});

test_that("sequences and databases arguments shape the columns", {

    r = annotateMiRNAs(nc, "hsa-miR-21-5p", sequences = FALSE,
                       databases = c("reactome", "HGNC"));
    expect_equal(colnames(r), c("input", "mimat", "mature", "mi", "precursor",
                                "source", "Reactome", "HGNC", "version"));
    expect_equal(r$Reactome, "R-HSA-5432789");
    expect_error(annotateMiRNAs(nc, "hsa-miR-21-5p", databases = "GeneCards"),
                 "Unknown database");
    expect_error(annotateMiRNAs(nc, 21), "should be 'character'");
    expect_error(annotateMiRNAs(nc, "hsa-miR-21-5p", sequences = NA),
                 "must be TRUE or FALSE");

});

test_that("empty and all-unknown input give all columns", {

    r = annotateMiRNAs(nc, character(0));
    expect_equal(nrow(r), 0L);
    expect_equal(colnames(r), colsMimat);
    expect_true(is.numeric(r$version));
    r = suppressMessages(annotateMiRNAs(nc, c("xyz", NA), type = "mi"));
    expect_equal(colnames(r), colsMi);
    expect_true(all(is.na(r$mi)));

});

test_that("partner cells have the same number of elements", {

    r = suppressMessages(annotateMiRNAs(nc, example.miRNAs));
    ok = !is.na(r$mi);
    n = function(x) lengths(strsplit(x[ok], ";", fixed = TRUE));
    expect_equal(n(r$mi), n(r$precursor));
    expect_equal(n(r$mi), n(r$precursor.sequence));
    expect_equal(n(r$mi), n(r$source));

});

test_that("names agree with translateMiRNAName where it returns a row", {

    t = suppressMessages(translateMiRNAName(nc, example.miRNAs,
                                            versions = currentVersion(nc)));
    r = suppressMessages(annotateMiRNAs(nc, example.miRNAs));
    k = match(t$input, r$input);
    expect_false(anyNA(k));
    expect_equal(r$mimat[k], t$mimat);
    expect_equal(r$mature[k], t[[paste0("v", currentVersion(nc))]]);

});
