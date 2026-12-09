test_that("is_ampvis2 errors on other objects and returns TRUE invisibly on ampvis2 objects", {
  expect_error(is_ampvis2(list()), "not in ampvis2 format")
  expect_invisible(is_ampvis2(ex))
  expect_true(is_ampvis2(ex))
})

test_that("checkReqPkg validates input and errors on missing packages", {
  expect_true(checkReqPkg("stats"))
  expect_error(checkReqPkg("thisPackageDoesNotExist"), "is required but not installed")
  expect_error(checkReqPkg("thisPackageDoesNotExist", " Extra info."), "Extra info.")
  expect_error(checkReqPkg(c("a", "b")))
  expect_error(checkReqPkg(""))
  # does not attach the package
  checkReqPkg("digest")
  expect_false("package:digest" %in% search())
})

test_that("amp_rarefy rarefies, messages, warns and errors correctly", {
  expect_error(amp_rarefy(list(), 10), "not in ampvis2 format")
  expect_error(amp_rarefy(ex, "a"), "must be numerical")
  reads <- colSums(ex$abund)
  expect_error(amp_rarefy(ex, max(reads) + 1), "larger than the largest")

  # rarefy to the smallest sample size, all samples get the same number of reads
  r <- amp_rarefy(ex, min(reads))
  expect_true(all(colSums(r$abund) == min(reads)))
  expect_identical(dimnames(r$abund), dimnames(ex$abund))

  # some samples have fewer reads
  between <- sort(reads)[2]
  expect_message(r <- amp_rarefy(ex, between), "have not been rarefied")
  expect_true(all(colSums(r$abund) <= between))

  # smaller than smallest sample
  expect_warning(r <- amp_rarefy(ex, 10), "smaller than the smallest")
  expect_true(all(colSums(r$abund) == 10))

  # reproducible
  expect_identical(amp_rarefy(ex, min(reads)), amp_rarefy(ex, min(reads)))
})

test_that("amp_rename handles empty taxonomy and prefixes", {
  d <- ex
  d$tax[1, c("Genus", "Species")] <- ""
  d$tax[2, "Phylum"] <- NA
  d$tax$Kingdom <- factor(d$tax$Kingdom)

  best <- amp_rename(d, tax_empty = "best")
  expect_false(any(grepl("^[kpcofgs]__$", unlist(best$tax))))
  expect_identical(best$tax[1, "Genus"], paste0("f__", best$tax[1, "Family"], "_", rownames(d$tax)[1]))
  expect_true(grepl("^k__", best$tax[2, "Phylum"]))
  expect_identical(rownames(best$tax), rownames(d$tax))
  # prefixes are removed
  expect_identical(best$tax[3, "Kingdom"], "Bacteria")

  otu <- amp_rename(d, tax_empty = "OTU")
  expect_identical(otu$tax[1, "Genus"], rownames(d$tax)[1])
  expect_identical(otu$tax[2, "Phylum"], rownames(d$tax)[2])

  rem <- amp_rename(d, tax_empty = "remove", tax_level = "Genus")
  expect_false(rownames(d$tax)[1] %in% rownames(rem$abund))
  expect_false(rownames(d$tax)[1] %in% rownames(rem$tax))

  # tax_class
  cls <- amp_rename(d, tax_class = "p__Actinobacteria", tax_empty = "best")
  idx <- which(d$tax$Phylum == "p__Actinobacteria")
  expect_identical(cls$tax$Phylum[idx], gsub("^c__", "", d$tax$Class[idx]))

  # species level added if missing
  d2 <- ex
  d2$tax$Species <- NULL
  expect_true("Species" %in% colnames(amp_rename(d2)$tax))
})

test_that("getLowestTaxLvl finds the lowest level", {
  expect_identical(getLowestTaxLvl(ex$tax, "Genus", "Phylum"), "Genus")
  expect_identical(getLowestTaxLvl(ex$tax, "Phylum", c("Species", "Class")), "Species")
  expect_identical(getLowestTaxLvl(ex$tax), "OTU")
  expect_identical(getLowestTaxLvl(ex$tax, NULL, "Order"), "Order")
})

test_that("aggregate_abund aggregates correctly in both formats", {
  long <- aggregate_abund(ex$abund, ex$tax, tax_aggregate = "Phylum", format = "long")
  expect_s3_class(long, "data.table")
  expect_true(all(c("Display", "Sample", "Abundance", "Sum") %in% colnames(long)))

  wide <- aggregate_abund(ex$abund, ex$tax, tax_aggregate = "Phylum", format = "abund")
  expect_s3_class(wide, "data.frame")
  expect_identical(sort(colnames(wide)), sort(colnames(ex$abund)))
  expected <- rowsum(ex$abund, ex$tax$Phylum)
  expect_equal(
    as.matrix(wide[rownames(expected), colnames(ex$abund)]),
    as.matrix(expected),
    ignore_attr = TRUE
  )
  # sums in long format match the wide format
  sums <- unique(long[, c("Display", "Sample", "Sum")])
  expect_equal(
    sums[Display == rownames(wide)[1] & Sample == colnames(wide)[1], Sum],
    wide[1, 1]
  )

  # tax_add adds the higher levels to the names
  added <- aggregate_abund(ex$abund, ex$tax, tax_aggregate = "Genus", tax_add = "Phylum", format = "abund")
  expect_true(all(grepl("; ", rownames(added))))

  # without sums
  nosums <- aggregate_abund(ex$abund, ex$tax, tax_aggregate = "Phylum", calcSums = FALSE)
  expect_false("Sum" %in% colnames(nosums))

  # unassigned OTUs are removed with a message
  tax <- ex$tax
  tax$Genus[1] <- "g__"
  tax$Genus[2] <- "g:"
  tax$Genus[3] <- ""
  expect_message(
    a <- aggregate_abund(ex$abund, tax, tax_aggregate = "Genus", format = "abund"),
    "3 OTUs \\(out of 10\\) with no assigned taxonomy"
  )
  expect_false(any(rownames(a) %in% c("g__", "g:", "")))

  # errors
  expect_error(aggregate_abund(ex$abund, ex$tax, format = "wide"), "format must be")
  ab <- ex$abund
  colnames(ab)[1] <- "Display"
  expect_error(aggregate_abund(ab, ex$tax), "named \"Display\"")
})

test_that("abundAreCounts and normaliseTo100 work", {
  expect_true(abundAreCounts(ex))
  n <- normaliseTo100(ex)
  expect_true(isTRUE(attr(n, "normalised")))
  expect_false(abundAreCounts(n))
  expect_equal(unname(colSums(n$abund)), rep(100, ncol(ex$abund)))
  expect_warning(normaliseTo100(n), "already been normalised")

  # samples with 0 reads are skipped instead of becoming NaN
  d <- ex
  d$abund[, 1] <- 0
  n <- normaliseTo100(d)
  expect_true(all(n$abund[, 1] == 0))
  expect_false(anyNA(n$abund))

  # only one OTU
  d <- ex
  d$abund <- d$abund[1, , drop = FALSE]
  d$tax <- d$tax[1, , drop = FALSE]
  n <- normaliseTo100(d)
  expect_true(all(n$abund == 100))
})

test_that("filter_otus filters by relative abundance", {
  expect_identical(filter_otus(ex, 0), ex)
  expect_identical(filter_otus(ex, "a"), ex)
  expect_message(f <- filter_otus(small, 1), "OTUs not present in more than 1%")
  expect_lt(nrow(f$abund), nrow(small$abund))
  expect_identical(rownames(f$abund), rownames(f$tax))
  expect_setequal(f$tree$tip.label, rownames(f$abund))
  expect_setequal(names(f$refseq), rownames(f$abund))
  # all kept OTUs reach the threshold in at least one sample
  rel <- apply(small$abund, 2, function(x) x / sum(x) * 100)
  expect_true(all(apply(rel[rownames(f$abund), ], 1, max) >= 1))
  expect_false(any(apply(rel[!rownames(rel) %in% rownames(f$abund), ], 1, max) >= 1))

  # nothing to filter
  expect_message(filter_otus(ex, 0.000001), "0 OTU's have been filtered")

  # normalised data is not normalised again
  n <- normaliseTo100(small)
  expect_message(fn <- filter_otus(n, 1), "have been filtered")
  expect_setequal(rownames(fn$abund), rownames(f$abund))

  # refseq names with taxonomy appended
  d <- small
  names(d$refseq) <- paste0(names(d$refseq), ";tax=something")
  f2 <- suppressMessages(filter_otus(d, 1))
  expect_length(f2$refseq, nrow(f2$abund))

  # refseq without names
  d <- small
  d$refseq <- unname(d$refseq)
  expect_warning(suppressMessages(filter_otus(d, 1)), "have not been filtered")

  expect_identical(filter_species, filter_otus)
})

test_that("dist.JSD returns a valid distance matrix", {
  dj <- dist.JSD(t(ex$abund))
  expect_s3_class(dj, "dist")
  expect_identical(attr(dj, "Size"), ncol(ex$abund))
  expect_true(all(dj >= 0))
  expect_identical(labels(dj), colnames(ex$abund))
})

test_that("dist.unifrac computes UniFrac distances and is independent of OTU order", {
  ab <- small$abund
  uw <- dist.unifrac(ab, small$tree, weighted = FALSE)
  expect_s3_class(uw, "dist")
  expect_true(all(uw >= 0 & uw <= 1))

  # same result when the OTU table rows are in another order than the tree tips
  uw2 <- dist.unifrac(ab[rev(rownames(ab)), ], small$tree, weighted = FALSE)
  expect_equal(uw, uw2)

  w <- dist.unifrac(ab, small$tree, weighted = TRUE, normalise = TRUE)
  w2 <- dist.unifrac(ab[rev(rownames(ab)), ], small$tree, weighted = TRUE, normalise = TRUE)
  expect_equal(w, w2)
  expect_true(all(w >= 0 & w <= 1))

  wn <- dist.unifrac(ab, small$tree, weighted = TRUE, normalise = FALSE)
  expect_s3_class(wn, "dist")

  # identical samples have distance 0
  ab2 <- ab[, 1:3]
  ab2[, 2] <- ab2[, 1]
  expect_equal(as.matrix(dist.unifrac(ab2, small$tree))[1, 2], 0)
  expect_equal(as.matrix(dist.unifrac(ab2, small$tree, weighted = TRUE))[1, 2], 0)

  # only two samples
  two <- dist.unifrac(ab[, 1:2], small$tree)
  expect_identical(attr(two, "Size"), 2L)

  # parallel
  skip_if_not_installed("doParallel")
  wp <- dist.unifrac(ab, small$tree, weighted = TRUE, num_threads = 2L)
  expect_equal(w, wp)
})

test_that("dist.unifrac input checks", {
  ab <- small$abund
  expect_error(dist.unifrac(ab, list()), "must be of class \"phylo\"")
  unrooted <- ape::unroot(small$tree)
  expect_error(dist.unifrac(ab, unrooted), "not rooted")
  nobl <- small$tree
  nobl$edge.length <- NULL
  expect_error(dist.unifrac(ab, nobl), "no branch lengths")
  expect_error(dist.unifrac(ab[-1, ], small$tree), "do not match")
  ab3 <- ab
  rownames(ab3)[1] <- "somethingelse"
  expect_error(dist.unifrac(ab3, small$tree), "do not match")
})

test_that("extractFunctions parses MiDAS field guide data", {
  fg <- list(
    list(
      name = "Ca Genus1",
      properties = list(
        Filamentous = list("In situ" = "Positive", "Other" = "Not Assessed"),
        AOB = list("In situ" = "Not Assessed", "Other" = "Positive")
      ),
      metabolism = list(
        PAO = list("In situ" = "Negative", "Other" = "Positive"),
        GAO = list("In situ" = "Not Assessed", "Other" = "Negative")
      )
    ),
    list(
      name = "Genus2",
      properties = list(
        Filamentous = list("In situ" = "Variable", "Other" = "Variable"),
        AOB = list("In situ" = "Not Assessed", "Other" = "Not Assessed")
      ),
      metabolism = list(
        PAO = list("In situ" = "Not Assessed", "Other" = "Variable")
      )
    )
  )
  out <- extractFunctions(fg)
  expect_s3_class(out, "data.frame")
  expect_identical(out$Genus, c("Ca_Genus1", "Genus2"))
  expect_identical(out$MiDAS, c("POS", "POS"))
  expect_identical(out$Filamentous, c("POS", "VAR"))
  expect_identical(out$AOB, c("POS", "NT"))
  expect_identical(out$PAO, c("NEG", "VAR"))
  expect_identical(out$GAO, c("NEG", "NT"))
})

test_that("as.data.table.DNAbin converts sequences", {
  dt <- data.table::as.data.table(small$refseq)
  expect_s3_class(dt, "data.table")
  expect_identical(dt$name, names(small$refseq))
  expect_true(all(nchar(dt$seq) == 60L))
})

test_that("matchOTUs renames OTUs by exact sequence matches", {
  d <- small
  # fasta with new names for the first 10 sequences (in reverse order)
  ref <- rev(d$refseq[1:10])
  names(ref) <- paste0("ASV", 10:1)

  m <- matchOTUs(d, ref)
  expect_s3_class(m, "ampvis2")
  old <- names(d$refseq)[1:10]
  # abundances follow the OTUs they belong to
  expect_identical(
    unname(unlist(m$abund["ASV1", ])),
    unname(unlist(d$abund[old[1], ]))
  )
  expect_identical(m$tax["ASV1", "Genus"], d$tax[old[1], "Genus"])
  expect_identical(rownames(m$tax), m$tax$OTU)
  expect_identical(rownames(m$abund), rownames(m$tax))
  expect_true(all(paste0("unmatched", 1:(nrow(d$abund) - 10)) %in% rownames(m$abund)))
  expect_setequal(m$tree$tip.label, rownames(m$abund))
  expect_setequal(names(m$refseq), rownames(m$abund))

  # keep the original names of unmatched
  m2 <- matchOTUs(d, ref, rename_unmatched = FALSE)
  expect_true(all(names(d$refseq)[-(1:10)] %in% rownames(m2$abund)))

  # different prefix
  m3 <- matchOTUs(d, ref, unmatched_prefix = "new")
  expect_true("new1" %in% rownames(m3$abund))

  # all matched
  all_ref <- d$refseq
  names(all_ref) <- paste0("X", seq_along(all_ref))
  m4 <- matchOTUs(d, all_ref)
  expect_setequal(rownames(m4$abund), names(all_ref))

  # from a file
  f <- withr::local_tempfile(fileext = ".fa")
  ape::write.FASTA(ref, f)
  m5 <- matchOTUs(d, f)
  expect_identical(m5$abund, m$abund)

  # with an OTU column in abund
  d6 <- d
  d6$abund$OTU <- rownames(d6$abund)
  m6 <- matchOTUs(d6, ref)
  expect_identical(m6$abund$OTU, rownames(m6$abund))

  # errors
  expect_error(matchOTUs(ex, ref), "No DNA sequences available")
  expect_error(matchOTUs(d, data.frame()), "must be of class")
})

test_that("unzip_file decompresses single file zip archives", {
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "file.txt")
  writeLines("a\tb\n1\t2", txt)
  expect_identical(unzip_file(txt), txt)

  zipfile <- file.path(dir, "file.zip")
  withr::with_dir(dir, utils::zip(zipfile, "file.txt", flags = "-q"))
  out <- unzip_file(zipfile)
  expect_identical(basename(out), "file.txt")
  expect_identical(readLines(out), readLines(txt))

  txt2 <- file.path(dir, "file2.txt")
  writeLines("x", txt2)
  zipfile2 <- file.path(dir, "file2.zip")
  withr::with_dir(dir, utils::zip(zipfile2, c("file.txt", "file2.txt"), flags = "-q"))
  expect_error(unzip_file(zipfile2), "more than 1 file")

  # a zip signature without any files in the central directory
  zipfile3 <- file.path(dir, "empty.zip")
  writeBin(c(charToRaw("PK\x03\x04"), as.raw(rep(0, 26)), charToRaw("PK\x05\x06"), as.raw(rep(0, 18))), zipfile3)
  expect_error(unzip_file(zipfile3), "No files in the zip file")
})

test_that("tax_levels are the expected levels", {
  expect_identical(tax_levels, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species", "OTU"))
})

test_that("extractGenus finds the genus in display strings", {
  expect_identical(
    extractGenus(c("Actinobacteria; Tetrasphaera", "Remaining taxa (5)"), c("Phylum", "Genus")),
    c("Tetrasphaera", NA_character_)
  )
  expect_identical(extractGenus("Tetrasphaera", "Genus"), "Tetrasphaera")
})

test_that("getMiDASFGData reads from the MiDAS field guide API", {
  skip_if_not_installed("jsonlite")
  local_mocked_bindings(read_json = function(path, ...) list(url = path), .package = "jsonlite")
  expect_match(getMiDASFGData()$url, "midasfieldguide.org/api")
})

test_that("amp_rename does not touch OTU names (#182)", {
  d <- small
  newnames <- paste0("g__", rownames(d$abund))
  rownames(d$abund) <- newnames
  rownames(d$tax) <- newnames
  d$tax$OTU <- newnames
  d$tree <- NULL
  d$refseq <- NULL
  r <- amp_rename(d)
  expect_identical(r$tax$OTU, newnames)
  expect_identical(rownames(r$tax), newnames)
  # prefixes are still removed from the taxonomy
  expect_false(any(grepl("^g__", d$tax$Genus) & grepl("^g__", r$tax$Genus)))
  h <- amp_heatmap(d, tax_aggregate = "OTU", tax_show = 3, textmap = TRUE)
  expect_true(all(startsWith(rownames(h), "g__OTU_")))
  o <- suppressMessages(amp_ordinate(d, filter_species = 0.5, species_plot = TRUE, detailed_output = TRUE))
  expect_false(anyNA(o$dspecies[, c("PC1", "PC2")]))
  expect_true(all(startsWith(o$dspecies$OTU, "g__OTU_")))
})

test_that("groupFactor combines variables and keeps factor level order", {
  md <- data.frame(
    a = factor(c("x", "y", "z", "x"), levels = c("z", "y", "x", "unused")),
    b = c("B", "A", "B", "A"),
    n = c(10, 2, 10, 2)
  )
  expect_identical(levels(groupFactor(md, "a")), c("z", "y", "x"))
  expect_identical(levels(groupFactor(md, "b")), c("A", "B"))
  expect_identical(levels(groupFactor(md, "n")), c("2", "10"))
  g <- groupFactor(md, c("a", "b"))
  expect_identical(as.character(g), c("x B", "y A", "z B", "x A"))
  expect_identical(levels(g), c("z B", "y A", "x A", "x B"))
  expect_identical(levels(groupFactor(md, c("b", "a"), sep = "; ")), c("A; y", "A; x", "B; z", "B; x"))
  expect_identical(levels(groupFactor(data.table::as.data.table(md), "a")), c("z", "y", "x"))
})
