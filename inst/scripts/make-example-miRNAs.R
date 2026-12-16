# Creates data/example-miRNAs.rdata, the example.miRNAs dataset.
#
# Input: tests/testthat/names.txt, a list of TaqMan assay names
# ("<miRNA name>-<assay id>", e.g. hsa-let-7a-4373169). The script drops the
# trailing assay id, which leaves 384 names: miRNA names from several miRBase
# versions, names that are not miRNAs, and duplicates.
#
# Run from the package root:
#   Rscript inst/scripts/make-example-miRNAs.R
#
# Author: Stefan Haunsberger

d <- read.table(file = file.path("tests", "testthat", "names.txt"),
    header = TRUE, stringsAsFactors = FALSE)
# Cut the name at its last "-", which removes the assay id
example.miRNAs <- substr(d$miRNA, 1,
    vapply(gregexpr("-", d$miRNA), function(p) tail(p, 1), integer(1)) - 1)
save(example.miRNAs, file = file.path("data", "example-miRNAs.rdata"))
