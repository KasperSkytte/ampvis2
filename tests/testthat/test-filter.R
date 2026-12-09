test_that("amp_filter_samples filters by metadata", {
  expect_error(amp_filter_samples(list()), "not in ampvis2 format")
  expect_message(
    d <- amp_filter_samples(small, Plant == "Aalborg East"),
    "8 samples and .* OTUs have been filtered"
  )
  expect_true(all(d$metadata$Plant == "Aalborg East"))
  expect_identical(colnames(d$abund), rownames(d$metadata))
  expect_identical(rownames(d$abund), rownames(d$tax))
  expect_true(all(rowSums(d$abund) > 0))
  expect_setequal(d$tree$tip.label, rownames(d$abund))
  expect_setequal(names(d$refseq), rownames(d$abund))

  # multiple conditions
  d <- suppressMessages(amp_filter_samples(small, Plant == "Aalborg East", Period == "Winter"))
  expect_identical(nrow(d$metadata), 4L)

  # nothing filtered
  expect_message(amp_filter_samples(small), "0 samples have been filtered")

  # keep absent OTUs
  d <- suppressMessages(amp_filter_samples(small, Plant == "Aalborg East", removeAbsentOTUs = FALSE))
  expect_identical(nrow(d$abund), nrow(small$abund))

  # empty result
  expect_error(suppressMessages(amp_filter_samples(small, Plant == "nothing")), "empty data")

  # alias
  expect_identical(amp_subset_samples, amp_filter_samples)
})

test_that("amp_filter_samples minreads, rarefy and normalise", {
  reads <- colSums(small$abund)
  cutoff <- sort(reads)[5]
  d <- suppressMessages(amp_filter_samples(small, minreads = cutoff))
  expect_true(all(colSums(d$abund) >= cutoff))
  expect_identical(ncol(d$abund), sum(reads >= cutoff))
  expect_identical(colnames(d$abund), rownames(d$metadata))

  expect_error(amp_filter_samples(small, minreads = "a"), "positive, whole number")
  expect_error(amp_filter_samples(small, minreads = 1.5), "positive, whole number")
  expect_error(amp_filter_samples(small, minreads = -1), "positive, whole number")
  expect_error(amp_filter_samples(small, minreads = max(reads) + 1), "Cannot subset samples with minimum")
  expect_error(
    amp_filter_samples(normaliseTo100(small), minreads = 10),
    "Cannot filter by a minimum number of reads when data is normalised"
  )

  d <- suppressMessages(amp_filter_samples(small, rarefy = min(reads)))
  expect_true(all(colSums(d$abund) == min(reads)))

  d <- suppressMessages(amp_filter_samples(small, normalise = TRUE))
  expect_equal(unname(colSums(d$abund)), rep(100, ncol(d$abund)))
  expect_true(attr(d, "normalised"))
})

test_that("amp_filter_samples checks refseq and tree classes", {
  d <- small
  d$refseq <- "a"
  expect_error(amp_filter_samples(d), "refseq element is not of class")
  d <- small
  d$tree <- "a"
  expect_error(amp_filter_samples(d), "tree element is not of class")
  d <- small
  d$refseq <- unname(d$refseq)
  expect_warning(suppressMessages(amp_filter_samples(d)), "have not been subsetted")
  d <- small
  names(d$refseq) <- paste0(names(d$refseq), ";tax")
  d2 <- suppressMessages(amp_filter_samples(d, Plant == "Aalborg East"))
  expect_length(d2$refseq, nrow(d2$abund))
})

test_that("amp_filter_taxa filters by taxonomy", {
  expect_error(amp_filter_taxa(list()), "not in ampvis2 format")
  expect_message(
    d <- amp_filter_taxa(small, tax_vector = c("p__Chloroflexi", "g__Tetrasphaera")),
    "OTUs have been filtered"
  )
  expect_true(all(d$tax$Phylum == "p__Chloroflexi" | d$tax$Genus == "g__Tetrasphaera"))
  expect_identical(rownames(d$abund), rownames(d$tax))
  expect_setequal(d$tree$tip.label, rownames(d$abund))
  expect_setequal(names(d$refseq), rownames(d$abund))

  # every level and OTU names can be matched
  for (lvl in c("Kingdom", "Class", "Order", "Family", "Species", "OTU")) {
    val <- small$tax[[lvl]][1]
    d <- suppressMessages(suppressWarnings(amp_filter_taxa(small, tax_vector = val)))
    expect_true(all(d$tax[[lvl]] == val))
  }

  # remove instead
  d <- suppressMessages(amp_filter_taxa(small, tax_vector = "p__Chloroflexi", remove = TRUE))
  expect_false(any(d$tax$Phylum == "p__Chloroflexi"))
  expect_identical(rownames(d$abund), rownames(d$tax))

  # normalise before filtering keeps relative abundances relative to all OTUs
  d <- suppressMessages(amp_filter_taxa(small, tax_vector = "p__Chloroflexi", normalise = TRUE))
  expect_true(all(colSums(d$abund) < 100))

  # nothing
  expect_message(amp_filter_taxa(small), "0 OTU's have been filtered")

  # samples without reads afterwards
  expect_warning(
    suppressMessages(amp_filter_taxa(small, tax_vector = names(which(apply(small$abund == 0, 1, any)))[1])),
    "0 total reads"
  )

  # refseq names with taxonomy appended
  d <- small
  names(d$refseq) <- paste0(names(d$refseq), ";tax")
  d2 <- suppressMessages(amp_filter_taxa(d, tax_vector = "p__Chloroflexi"))
  expect_length(d2$refseq, nrow(d2$abund))

  # class checks
  d <- small
  d$refseq <- "a"
  expect_error(amp_filter_taxa(d), "refseq element is not of class")
  d <- small
  d$tree <- "a"
  expect_error(amp_filter_taxa(d), "tree element is not of class")

  expect_identical(amp_subset_taxa, amp_filter_taxa)
})
