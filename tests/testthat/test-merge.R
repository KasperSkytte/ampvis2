split_small <- function() {
  list(
    a = suppressMessages(amp_filter_samples(small, Plant == "Aalborg East")),
    b = suppressMessages(amp_filter_samples(small, Plant == "Aalborg West"))
  )
}

test_that("amp_merge_ampvis2 merges by DNA sequence", {
  s <- split_small()
  m <- amp_merge_ampvis2(s$a, s$b)
  expect_s3_class(m, "ampvis2")
  expect_setequal(colnames(m$abund), colnames(small$abund))
  # OTUs are named by their sequence
  seqs <- vapply(as.character(small$refseq), paste, character(1), collapse = "")
  expect_setequal(rownames(m$abund), seqs)
  expect_identical(rownames(m$abund), rownames(m$tax))
  # read counts are preserved
  expect_equal(sum(m$abund), sum(small$abund))
  otu <- rownames(small$abund)[1]
  expect_equal(
    unlist(m$abund[seqs[[otu]], colnames(small$abund)]),
    unlist(small$abund[otu, ]),
    ignore_attr = TRUE
  )
  expect_identical(m$tax[seqs[[otu]], "Genus"], small$tax[otu, "Genus"])
})

test_that("amp_merge_ampvis2 renames OTUs by matching sequences", {
  s <- split_small()
  ref <- small$refseq[1:5]
  m <- amp_merge_ampvis2(s$a, s$b, refseq_names = ref)
  expect_true(all(names(ref) %in% rownames(m$abund)))
  expect_true(any(grepl("^unmatched", rownames(m$abund))))

  m2 <- amp_merge_ampvis2(s$a, s$b, refseq_names = ref, unmatched_prefix = "new")
  expect_true(any(grepl("^new", rownames(m2$abund))))

  # unmatched keep their (sequence) names
  m3 <- amp_merge_ampvis2(s$a, s$b, refseq_names = ref, rename_unmatched = FALSE)
  expect_false(any(grepl("^unmatched", rownames(m3$abund))))
  expect_true(all(names(ref) %in% rownames(m3$abund)))
})

test_that("amp_merge_ampvis2 merges by OTU name", {
  s <- split_small()
  m <- amp_merge_ampvis2(s$a, s$b, by_refseq = FALSE)
  expect_setequal(rownames(m$abund), rownames(small$abund))
  expect_s3_class(m$refseq, "DNAbin")

  # one object without sequences
  b <- s$b
  b$refseq <- NULL
  expect_warning(m <- amp_merge_ampvis2(s$a, b, by_refseq = FALSE), "All objects must have sequences")
  expect_null(m$refseq)
})

test_that("amp_merge_ampvis2 errors", {
  s <- split_small()
  b <- s$b
  b$refseq <- NULL
  expect_error(amp_merge_ampvis2(s$a, b), "must have DNA sequences loaded")
  # duplicate samples are not allowed, also when merging by OTU name
  expect_error(
    amp_merge_ampvis2(s$a, s$a, by_refseq = FALSE),
    "occurs more than once between the objects \\(according to abundance table\\)"
  )
  a2 <- s$a
  a2$metadata[[1]][1] <- s$b$metadata[[1]][1]
  expect_error(
    amp_merge_ampvis2(a2, s$b, by_refseq = FALSE),
    "according to sample metadata"
  )
  expect_error(
    amp_merge_ampvis2(normaliseTo100(s$a), s$b, by_refseq = FALSE),
    "either normalised or not"
  )
  expect_error(amp_merge_ampvis2(s$a, list()), "not an ampvis2-class object")
})

test_that("amp_merge_ampvis2 warns about conflicting taxonomy", {
  s <- split_small()
  b <- s$b
  b$tax$Genus[1] <- "g__Different"
  expect_warning(m <- amp_merge_ampvis2(s$a, b), "conflicting taxonomy")
  expect_identical(nrow(m$discarded_tax), 1L)
})

test_that("amp_merge_replicates merges samples by a metadata variable", {
  expect_error(amp_merge_replicates(list(), "Plant"), "not in ampvis2 format")
  expect_error(amp_merge_replicates(small, c("a", "b")), "length 1")
  expect_error(amp_merge_replicates(small, "nothing"), "not found among metadata")

  m <- amp_merge_replicates(small, "Plant")
  expect_s3_class(m, "ampvis2")
  expect_identical(colnames(m$abund), c("Aalborg East", "Aalborg West"))
  expect_identical(rownames(m$metadata), colnames(m$abund))
  expect_identical(colnames(m$metadata)[1], "Plant")
  # the mean of the replicates
  east <- small$metadata$SampleID[small$metadata$Plant == "Aalborg East"]
  expect_equal(
    m$abund[, "Aalborg East"],
    unname(rowMeans(small$abund[, east])),
    ignore_attr = TRUE
  )
  expect_equal(rownames(m$abund), rownames(small$abund))

  # metadata in another order than the abundance table gives the same result
  s2 <- small
  s2$metadata <- s2$metadata[rev(seq_len(nrow(s2$metadata))), ]
  m2 <- amp_merge_replicates(s2, "Plant")
  expect_equal(m2$abund[, colnames(m$abund)], m$abund)

  # samples not part of any group are kept as is
  s3 <- small
  s3$metadata$Rep <- NA
  s3$metadata$Rep[1:2] <- "rep1"
  s3$metadata$Rep[3] <- ""
  m3 <- amp_merge_replicates(s3, "Rep")
  expect_identical(ncol(m3$abund), ncol(small$abund) - 1L)
  expect_true("rep1" %in% colnames(m3$abund))
  expect_true(small$metadata$SampleID[3] %in% colnames(m3$abund))
  expect_equal(
    m3$abund[, small$metadata$SampleID[3]],
    small$abund[, small$metadata$SampleID[3]],
    ignore_attr = TRUE
  )

  # rounding
  up <- amp_merge_replicates(small, "Plant", round = "up")
  expect_true(all(up$abund %% 1 == 0))
  expect_true(all(up$abund >= m$abund))
  down <- amp_merge_replicates(small, "Plant", round = "down")
  expect_true(all(down$abund <= m$abund))
  expect_equal(amp_merge_replicates(small, "Plant", round = "other")$abund, m$abund)
  expect_warning(amp_merge_replicates(normaliseTo100(small), "Plant", round = "up"), "rounding up or down")

  expect_identical(amp_mergereplicates, amp_merge_replicates)
})
