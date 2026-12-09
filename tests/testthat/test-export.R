test_that("amp_export_long returns long format data", {
  expect_error(amp_export_long(list()), "not in ampvis2 format")
  l <- amp_export_long(ex)
  expect_s3_class(l, "data.table")
  expect_identical(nrow(l), length(as.matrix(ex$abund)))
  expect_identical(colnames(l)[1:3], c("SampleID", "OTU", "count"))
  expect_true(all(c(colnames(ex$metadata), colnames(ex$tax)) %in% colnames(l)))
  expect_identical(sum(l$count), sum(ex$abund))
  expect_identical(
    l[SampleID == colnames(ex$abund)[2] & OTU == "OTU_3", count],
    ex$abund["OTU_3", 2]
  )

  l2 <- amp_export_long(ex, metadata_vars = NULL, tax_levels = "OTU")
  expect_identical(colnames(l2), c("SampleID", "OTU", "count"))

  l3 <- amp_export_long(ex, metadata_vars = "Plant", tax_levels = "Genus")
  expect_setequal(colnames(l3), c("SampleID", "OTU", "count", "Plant", "Genus"))
})

test_that("amp_export_otutable writes the otutable", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "otutable")
  expect_error(amp_export_otutable(list()), "not in ampvis2 format")
  amp_export_otutable(ex, filename = f)
  out <- data.table::fread(paste0(f, ".csv"), data.table = FALSE)
  expect_identical(colnames(out)[1], "OTU")
  expect_true(all(colnames(ex$abund) %in% colnames(out)))
  expect_identical(nrow(out), nrow(ex$abund))
  # sorted by total abundance
  expect_identical(out$OTU[1], names(which.max(rowSums(ex$abund))))

  # rename samples by a metadata variable and sort them
  md <- ex$metadata
  ex2 <- ex
  ex2$metadata$NewID <- paste0("S", seq_len(nrow(md)))
  amp_export_otutable(ex2, filename = f, id = "NewID", sort_samples = rev(paste0("S", seq_len(nrow(md)))), extension = "tsv")
  out <- data.table::fread(paste0(f, ".tsv"), data.table = FALSE)
  expect_identical(colnames(out)[2:9], rev(paste0("S", seq_len(nrow(md)))))

  # a single sample
  one <- suppressMessages(amp_filter_samples(ex2, NewID == "S1"))
  expect_no_error(amp_export_otutable(one, filename = f, id = "NewID"))
  out <- data.table::fread(paste0(f, ".csv"), data.table = FALSE)
  expect_true("S1" %in% colnames(out))

  # normalised
  amp_export_otutable(ex, filename = f, normalise = TRUE)
  out <- data.table::fread(paste0(f, ".csv"), data.table = FALSE)
  expect_equal(sum(out[[colnames(ex$abund)[1]]]), 100)

  # md5 in the filename
  skip_if_not_installed("digest")
  amp_export_otutable(ex, filename = f, md5 = TRUE)
  expect_true(any(grepl("^otutable_[0-9a-f]{32}\\.csv$", list.files(dir))))

  # errors
  expect_error(amp_export_otutable(ex, filename = f, id = "nothing"), "not found in metadata")
  expect_error(amp_export_otutable(ex, filename = f, id = "Plant"), "not unique for each sample")
  expect_error(amp_export_otutable(ex, filename = f, sort_samples = "a"), "does not match")
})

test_that("amp_export_fasta writes sequences", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "seqs.fa")
  expect_error(amp_export_fasta(list()), "not in ampvis2 format")
  expect_error(amp_export_fasta(ex, filename = f), "No \"refseq\" element")
  d <- small
  d$refseq <- "a"
  expect_error(amp_export_fasta(d, filename = f), "not of class \"DNAbin\"")

  amp_export_fasta(small, filename = f)
  seqs <- ape::read.FASTA(f)
  expect_length(seqs, length(small$refseq))
  expect_true(all(grepl("; Bacteria|; k__Bacteria", names(seqs))))
  expect_identical(sub(";.*", "", names(seqs)), names(small$refseq))

  # taxonomy already in the names is not duplicated
  d <- small
  names(d$refseq) <- paste0(names(d$refseq), ";oldtax")
  amp_export_fasta(d, filename = f)
  seqs <- ape::read.FASTA(f)
  expect_false(any(grepl("oldtax", names(seqs))))

  # without taxonomy
  amp_export_fasta(small, filename = f, tax = FALSE)
  seqs <- ape::read.FASTA(f)
  expect_identical(names(seqs), names(small$refseq))
})
