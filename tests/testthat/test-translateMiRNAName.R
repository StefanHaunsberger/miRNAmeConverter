# Test functions for translateMiRNAName function
#
# Author: Stefan Haunsberger
###############################################################################

require(miRNAmeConverter);

context("translateMiRNAName");

nc = MiRNANameConverter();

test_that("Checking only miRNA name return value", {

			# hsa-miR-220 is a dead entry
			# RNU-6 is not a miRNA
			# hsa-let-7a-3p and hsa-let-7a* are the same
         #  miRNA (only different version name)
			# hsa-miR-422 is now hsa-miR-378a-3p
			miRNAs = c("hsa-miR-422b", "hsa-let-7a*", "hsa-let-7a",
			           "hsa-let-7a-3p", "RNU-6", "hsa-miR-516a-3p", "hsa-miR-220");
         # miRNAs = c("hsa-miR-422b", "hsa-let-7a*",
			#            "hsa-let-7a", "hsa-let-7a-3p");
			target = c("hsa-let-7a-5p", "hsa-miR-378a-3p", "hsa-let-7a-3p");
			# target = c("hsa-let-7a-5p", "hsa-miR-378a-3p",
			#              "hsa-let-7a-3p", "RNU-6");
			# target = c("hsa-let-7a-5p", "hsa-miR-378a-3p");

			expect_equal((translateMiRNAName(nc, miRNAs, versions = c(21.0), verbose = FALSE))$v21.0,
			             target);

		});

test_that("Checking attribute 'description' and 'sequence'", {

			miRNAs = c("sla-miR-29b", "ebv-miR-BART3-5p", "mmu-miR-302b*",
			           "mmu-miR-872", "ebv-miR-BART5", "bpcv1-miR-B23");
			target = data.frame(mimat = c("MIMAT0002440", "MIMAT0003373",
			                              "MIMAT0003410", "MIMAT0003413",
			                              "MIMAT0004934"),
										input = c("sla-miR-29b", "mmu-miR-302b*",
										          "ebv-miR-BART3-5p", "ebv-miR-BART5",
										          "mmu-miR-872"),
										v21.0 = c("sla-miR-29b", "mmu-miR-302b-5p",
										          "ebv-miR-BART3-5p", "ebv-miR-BART5-5p",
										          "mmu-miR-872-5p"),
										stringsAsFactors = FALSE);
			rownames(target) = c("MIMAT0002440", "MIMAT0003373",
			                     "MIMAT0003410", "MIMAT0003413", "MIMAT0004934");
			attr(target, 'description') =
			   data.frame(input.miRNA = c("bpcv1-miR-B23", "ebv-miR-BART3-5p",
			                              "ebv-miR-BART5", "mmu-miR-302b*",
			                              "mmu-miR-872", "sla-miR-29b"),
			              information = c("This name is not listed in any miRBase version.",
			                              "OK", "OK", "OK", "OK", "OK"),
			              row.names = c("bpcv1-miR-B23",
			                            "ebv-miR-BART3-5p",
			                            "ebv-miR-BART5",
			                            "mmu-miR-302b*",
			                            "mmu-miR-872", "sla-miR-29b"),
                     stringsAsFactors = FALSE);
			
			attr(target, 'sequence') =
			    data.frame(mimat = c("MIMAT0002440", "MIMAT0003373",
			                         "MIMAT0003410", "MIMAT0003413",
			                         "MIMAT0004934"),
                        input = c("sla-miR-29b", "mmu-miR-302b*",
                                  "ebv-miR-BART3-5p", "ebv-miR-BART5",
                                  "mmu-miR-872"),
		                v21.0 = c("UAGCACCAUUUGAAAUCAGU",
		                          "ACUUUAACAUGGGAAUGCUUUCU",
		                          "ACCUAGUGUUAGUGUUGUGCU",
		                          "CAAGGUGAAUAUAGCUGCCCAUCG",
		                          "AAGGUUACUUGUUAGUUCAGG"),
			               row.names = c("MIMAT0002440", "MIMAT0003373",
			                             "MIMAT0003410", "MIMAT0003413",
			                             "MIMAT0004934"),
			               stringsAsFactors = FALSE);
			
			expect_equal(translateMiRNAName(nc, miRNAs, versions = c(21.0), verbose = FALSE), target);

		});

test_that("Checking attribute 'description' as well incl. sequenceFormat=2", {

			miRNAs = c("sla-miR-29b", "ebv-miR-BART3-5p", "mmu-miR-302b*",
			           "mmu-miR-872", "ebv-miR-BART5", "bpcv1-miR-B23");
			target = data.frame(mimat = c("MIMAT0002440", "MIMAT0003373",
			                              "MIMAT0003410", "MIMAT0003413",
			                              "MIMAT0004934"),
					input = c("sla-miR-29b", "mmu-miR-302b*", "ebv-miR-BART3-5p",
					          "ebv-miR-BART5", "mmu-miR-872"),
					v21.0 = c("sla-miR-29b", "mmu-miR-302b-5p", "ebv-miR-BART3-5p",
					          "ebv-miR-BART5-5p", "mmu-miR-872-5p"),
					row.names = c("MIMAT0002440", "MIMAT0003373", "MIMAT0003410",
					              "MIMAT0003413", "MIMAT0004934"),
					stringsAsFactors = FALSE);
			attr(target, 'description') =
			   data.frame(input.miRNA = c("bpcv1-miR-B23", "ebv-miR-BART3-5p",
			                              "ebv-miR-BART5", "mmu-miR-302b*",
			                              "mmu-miR-872", "sla-miR-29b"),
					information = c("This name is not listed in any miRBase version.",
					                "OK", "OK", "OK", "OK", "OK"),
					row.names = c("bpcv1-miR-B23",
					              "ebv-miR-BART3-5p",
					              "ebv-miR-BART5",
					              "mmu-miR-302b*",
					              "mmu-miR-872", "sla-miR-29b"),
					stringsAsFactors = FALSE);
			attr(target, 'sequence') =
			    data.frame(mimat = c("MIMAT0002440", "MIMAT0003373",
			                         "MIMAT0003410", "MIMAT0003413",
			                         "MIMAT0004934"),
			               input = c("sla-miR-29b", "mmu-miR-302b*",
			                         "ebv-miR-BART3-5p",
			                         "ebv-miR-BART5", "mmu-miR-872"),
			               v21.0m = c("sla-miR-29b", "mmu-miR-302b-5p",
			                          "ebv-miR-BART3-5p", "ebv-miR-BART5-5p",
			                          "mmu-miR-872-5p"),
			               v21.0s = c("UAGCACCAUUUGAAAUCAGU",
			                         "ACUUUAACAUGGGAAUGCUUUCU",
			                         "ACCUAGUGUUAGUGUUGUGCU",
			                         "CAAGGUGAAUAUAGCUGCCCAUCG",
			                         "AAGGUUACUUGUUAGUUCAGG"),
			               row.names = c("MIMAT0002440", "MIMAT0003373",
			                             "MIMAT0003410", "MIMAT0003413",
			                             "MIMAT0004934"),
			               stringsAsFactors = FALSE);
		    names(attr(target, 'sequence')) = c("mimat", "input", "v21.0-miRNA",
		                                        "v21.0-Sequence");
			expect_equal(translateMiRNAName(nc,
			                                miRNAs,
			                                versions = c(21.0), 
			                                sequenceFormat = 2,
			                                verbose = FALSE), target);

		});

test_that("v22.1 alias yields identical results to v22.0", {

            # miRBase 22.1 only updated the high-confidence subset; sequences,
            # accessions and names are identical to v22.0. Translating to 22.1
            # must therefore agree with 22.0 row-for-row.
            miRNAs = c("hsa-let-7a", "hsa-miR-29a", "mmu-miR-872")

            r220 = translateMiRNAName(nc, miRNAs,
                                      versions = c(22.0), verbose = FALSE)
            r221 = translateMiRNAName(nc, miRNAs,
                                      versions = c(22.1), verbose = FALSE)

            expect_equal(r220$v22.0, r221$v22.1)
            expect_equal(attr(r220, "sequence")$v22.0,
                         attr(r221, "sequence")$v22.1)

        });

test_that("currentVersion is 23.1 and validVersions covers 22.0-23.1", {

            expect_equal(currentVersion(nc), 23.1)
            for (v in c(22.0, 22.1, 23.0, 23.1)) {
                expect_true(v %in% validVersions(nc), info = v)
            }

        });

test_that("names renamed in miRBase 23 translate to the new name", {

            # miRBase 23 renamed hsa-miR-107 to hsa-miR-107-3p (MIMAT0000104)
            # when the 5p arm was added.
            r = translateMiRNAName(nc, "hsa-miR-107",
                                   versions = c(22.0, 23.0, 23.1), verbose = FALSE)
            expect_equal(r$v22.0, "hsa-miR-107")
            expect_equal(r$v23.0, "hsa-miR-107-3p")
            expect_equal(r$v23.1, "hsa-miR-107-3p")

        });

rm(nc);
