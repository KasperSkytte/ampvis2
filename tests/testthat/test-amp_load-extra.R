otus_only <- example_otutable[, c(1:8, 16)]

test_that("taxonomy rows are always in the same order as the abundance table", {
  tax <- example_taxonomy[rev(seq_len(nrow(example_taxonomy))), ]
  d <- amp_load(otus_only, example_metadata, taxonomy = tax)
  expect_identical(rownames(d$abund), rownames(d$tax))
  expect_identical(d$tax$OTU, rownames(d$tax))
  # values follow the OTU
  expect_identical(d$tax["OTU_1", "Genus"], as.character(example_taxonomy["OTU_1", "Genus"]))
})

test_that("abundance columns are ordered by the metadata", {
  md <- example_metadata[rev(seq_len(nrow(example_metadata))), ]
  d <- amp_load(example_otutable, md)
  expect_identical(colnames(d$abund), rownames(d$metadata))
  expect_identical(colnames(d$abund), rev(example_metadata$SampleID))
})

test_that("OTUs missing in taxonomy are kept with an empty taxonomy", {
  tax <- example_taxonomy[3:10, ]
  expect_warning(
    d <- amp_load(otus_only, example_metadata, taxonomy = tax),
    "2 OTU's are missing in taxonomy"
  )
  expect_identical(nrow(d$abund), 10L)
  expect_identical(rownames(d$abund), rownames(d$tax))
  expect_identical(d$tax["OTU_1", "Genus"], "")
  expect_identical(d$tax["OTU_1", "OTU"], "OTU_1")
  expect_false(anyNA(d$tax))
})

test_that("one OTU missing in taxonomy is mentioned by name", {
  tax <- example_taxonomy[2:10, ]
  expect_warning(
    amp_load(otus_only, example_metadata, taxonomy = tax),
    "1 OTU \\(OTU_1\\) is missing"
  )
})

test_that("one OTU in taxonomy not in otutable", {
  expect_warning(
    amp_load(otus_only[2:10, ], example_metadata, taxonomy = example_taxonomy),
    "1 OTU in taxonomy not present in otutable has been removed"
  )
})

test_that("no matching OTUs between otutable and taxonomy errors", {
  tax <- example_taxonomy
  tax$OTU <- paste0("x", tax$OTU)
  expect_error(
    amp_load(otus_only, example_metadata, taxonomy = tax),
    "No OTU's match between otutable and taxonomy"
  )
})

test_that("a Domain column is used as Kingdom", {
  tax <- example_taxonomy
  colnames(tax)[colnames(tax) == "Kingdom"] <- "Domain"
  d <- amp_load(otus_only, example_metadata, taxonomy = tax)
  expect_identical(colnames(d$tax), tax_levels)
  expect_identical(d$tax$Kingdom, as.character(example_taxonomy$Kingdom))

  # lower case column names are accepted too
  tax2 <- example_taxonomy
  colnames(tax2) <- tolower(colnames(tax2))
  d2 <- amp_load(otus_only, example_metadata, taxonomy = tax2)
  expect_identical(d2$tax$Genus, as.character(example_taxonomy$Genus))

  # both is an error
  tax$Kingdom <- tax$Domain
  expect_error(
    amp_load(otus_only, example_metadata, taxonomy = tax),
    "both Domain and Kingdom"
  )
})

test_that("metadata is created if missing", {
  expect_warning(d <- amp_load(example_otutable), "No sample metadata provided")
  expect_identical(colnames(d$metadata), c("SampleID", "DummyVariable"))
  expect_identical(d$metadata$SampleID, colnames(d$abund))
})

test_that("non-matching samples between metadata and otutable", {
  md <- example_metadata
  md$SampleID[1] <- "something"
  expect_warning(
    d <- amp_load(example_otutable, md),
    "Only 7 of 9 unique sample names match"
  )
  expect_identical(ncol(d$abund), 7L)

  md$SampleID <- paste0("x", md$SampleID)
  expect_error(amp_load(example_otutable, md), "No sample names match")
})

test_that("non-numeric abundance columns errors", {
  ot <- example_otutable
  ot$text <- "a"
  expect_error(amp_load(ot, example_metadata), "non-numeric columns")
})

test_that("NA abundances become 0", {
  ot <- example_otutable
  ot[1, 1] <- NA
  d <- amp_load(ot, example_metadata)
  expect_equal(d$abund[1, 1], 0)
})

test_that("pruneSingletons removes singletons", {
  ot <- example_otutable
  ot[1, 1:8] <- c(1L, rep(0L, 7))
  expect_message(
    d <- amp_load(ot, example_metadata, pruneSingletons = TRUE),
    "1 singleton has been removed"
  )
  expect_false("OTU_1" %in% rownames(d$abund))
  expect_identical(rownames(d$abund), rownames(d$tax))

  ot[2, 1:8] <- c(0L, 1L, rep(0L, 6))
  expect_message(amp_load(ot, example_metadata, pruneSingletons = TRUE), "2 singletons have been removed")

  expect_message(amp_load(example_otutable, example_metadata, pruneSingletons = TRUE), "No singletons found")

  ot <- example_otutable
  ot[1, 1] <- 0.5
  expect_error(amp_load(ot, example_metadata, pruneSingletons = TRUE), "non-integer values")
})

test_that("removeAbsentOTUs removes OTUs with no reads", {
  ot <- example_otutable
  ot[1, 1:8] <- 0L
  expect_message(d <- amp_load(ot, example_metadata), "1 OTU with 0 total abundance across all samples has been removed")
  expect_false("OTU_1" %in% rownames(d$abund))
  ot[2, 1:8] <- 0L
  expect_message(amp_load(ot, example_metadata), "2 OTUs with 0 total abundance across all samples have been removed")
  d <- amp_load(ot, example_metadata, removeAbsentOTUs = FALSE)
  expect_true("OTU_1" %in% rownames(d$abund))
})

test_that("amp_load reads delimited text files and passes on arguments", {
  dir <- withr::local_tempdir()
  otufile <- file.path(dir, "otutable.csv")
  data.table::fwrite(example_otutable, otufile, sep = ";")
  mdfile <- file.path(dir, "metadata.txt")
  data.table::fwrite(example_metadata, mdfile, sep = "\t")
  d <- amp_load(otufile, mdfile, sep = ";")
  expect_s3_class(d, "ampvis2")
  expect_identical(dim(d$abund), c(10L, 8L))

  # gzip compressed
  skip_if_not_installed("R.utils")
  gzfile <- file.path(dir, "otutable.tsv.gz")
  data.table::fwrite(example_otutable, gzfile, sep = "\t")
  d2 <- amp_load(gzfile, example_metadata)
  expect_identical(d2$abund, d$abund)

  # separate taxonomy file
  taxfile <- file.path(dir, "taxonomy.csv")
  data.table::fwrite(example_taxonomy, taxfile)
  d3 <- amp_load(otufile, mdfile, taxonomy = taxfile, sep = ";")
  expect_identical(d3$tax$Genus, d$tax$Genus)
})

test_that("amp_load reads excel files", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  dir <- withr::local_tempdir()
  otufile <- file.path(dir, "otutable.xlsx")
  writexl::write_xlsx(example_otutable, otufile)
  mdfile <- file.path(dir, "metadata.xlsx")
  writexl::write_xlsx(example_metadata, mdfile)
  # additional arguments are passed on to read_excel()
  d <- amp_load(otufile, mdfile, sheet = 1)
  expect_s3_class(d, "ampvis2")
  expect_identical(dim(d$abund), c(10L, 8L))
})

test_that("unsupported files and empty data errors", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "file.pdf")
  writeLines("x", f)
  expect_error(amp_load(f), "Unsupported file type \".pdf\"")
  expect_error(import(data.frame()), "is empty")
})

test_that("fasta and tree are loaded from files and objects", {
  dir <- withr::local_tempdir()
  ref <- small$refseq
  tree <- small$tree
  fastafile <- file.path(dir, "seqs.fa")
  ape::write.FASTA(ref, fastafile)
  treefile <- file.path(dir, "tree.nwk")
  ape::write.tree(tree, treefile)

  otutable <- cbind(small$abund, small$tax)
  d <- amp_load(otutable, small$metadata, fasta = fastafile, tree = treefile)
  expect_s3_class(d$refseq, "DNAbin")
  expect_identical(names(d$refseq), rownames(d$abund))
  expect_s3_class(d$tree, "phylo")
  expect_setequal(d$tree$tip.label, rownames(d$abund))

  # extra arguments meant for other readers are ignored by read.FASTA/read.tree
  d2 <- amp_load(otutable, small$metadata, fasta = fastafile, tree = treefile, sep = "\t")
  expect_identical(d2$refseq, d$refseq)

  # objects, in another order, with extra sequences and tips
  ref2 <- c(rev(ref), ape::as.DNAbin(list(extra = c("a", "c"))))
  d3 <- amp_load(otutable, small$metadata, fasta = ref2, tree = tree)
  expect_identical(names(d3$refseq), rownames(d3$abund))

  # some missing sequences
  expect_warning(
    d4 <- amp_load(otutable, small$metadata, fasta = ref[-1]),
    "1 OTU\\(s\\) have no matching sequence"
  )
  expect_length(d4$refseq, nrow(d4$abund) - 1L)

  # errors
  expect_error(amp_load(otutable, small$metadata, fasta = list()), "must be of class \"DNAbin\"")
  nomatch <- ref
  names(nomatch) <- paste0("x", names(nomatch))
  expect_error(amp_load(otutable, small$metadata, fasta = nomatch), "No sequences match")
  expect_error(amp_load(otutable, small$metadata, tree = list()), "must be of class \"phylo\"")
  tree2 <- tree
  tree2$tip.label <- paste0("x", tree2$tip.label)
  expect_error(amp_load(otutable, small$metadata, tree = tree2), "No tree tip labels match")
})

test_that("amp_load works with a phyloseq object", {
  skip_if_not_installed("phyloseq")
  skip_if_not_installed("Biostrings")
  otu <- phyloseq::otu_table(as.matrix(small$abund), taxa_are_rows = TRUE)
  tax <- phyloseq::tax_table(as.matrix(small$tax[, 1:7]))
  md <- phyloseq::sample_data(small$metadata[, -1])
  ref <- Biostrings::DNAStringSet(
    vapply(as.character(small$refseq), paste, character(1), collapse = "")
  )
  physeq <- phyloseq::phyloseq(otu, tax, md, small$tree, ref)

  expect_message(d <- amp_load(physeq), "Phyloseq object provided")
  expect_s3_class(d, "ampvis2")
  expect_identical(dim(d$abund), dim(small$abund))
  expect_identical(d$tax[rownames(small$tax), "Genus"], small$tax$Genus)
  expect_identical(colnames(d$metadata)[1], "SampleID")
  expect_s3_class(d$tree, "phylo")
  expect_s3_class(d$refseq, "DNAbin")

  # metadata with sample ID's in the first column
  md2 <- phyloseq::sample_data(small$metadata)
  physeq2 <- phyloseq::phyloseq(otu, tax, md2)
  d2 <- suppressMessages(amp_load(physeq2))
  expect_identical(d2$metadata$SampleID, small$metadata$SampleID)

  # sample ID's in another column than the first errors
  md3 <- small$metadata[, c(2, 1, 3:5)]
  physeq3 <- phyloseq::phyloseq(otu, tax, phyloseq::sample_data(md3))
  expect_error(suppressMessages(amp_load(physeq3)), "must be in the first column")

  # a SampleID column that doesn't contain the sample ID's errors
  md4 <- small$metadata[, -1]
  md4$SampleID <- "x"
  physeq4 <- phyloseq::phyloseq(otu, tax, phyloseq::sample_data(md4))
  expect_error(suppressMessages(amp_load(physeq4)), "already named \"SampleID\"")

  # OTUs as columns and no metadata
  otu_t <- phyloseq::otu_table(t(as.matrix(small$abund)), taxa_are_rows = FALSE)
  physeq5 <- phyloseq::phyloseq(otu_t, tax)
  expect_warning(d5 <- suppressMessages(amp_load(physeq5)), "No sample metadata")
  expect_identical(dim(d5$abund), dim(small$abund))

  # no taxonomy errors
  physeq6 <- phyloseq::phyloseq(otu, md)
  expect_error(suppressMessages(amp_load(physeq6)), "No taxonomy found")
})

test_that("BIOM files with metadata and taxonomy are parsed", {
  skip_if_not_installed("biomformat")
  d <- suppressWarnings(amp_load("../testdata/rich_sparse_otu_table.biom"))
  expect_true(ncol(d$metadata) > 1)
  expect_true(any(nchar(d$tax$Phylum) > 0))
  # provided metadata takes precedence
  md <- data.frame(SampleID = colnames(d$abund), Group = "a")
  d2 <- suppressWarnings(amp_load("../testdata/rich_sparse_otu_table.biom", metadata = md))
  expect_identical(colnames(d2$metadata), c("SampleID", "Group"))
})

test_that("print.ampvis2 prints a summary", {
  out <- capture.output(print(small))
  expect_true(any(grepl("Summary of OTU table", out)))
  expect_true(any(grepl("Assigned taxonomy", out)))
  expect_true(any(grepl("Metadata variables: 5", out)))
  out <- capture.output(print(normaliseTo100(small)))
  expect_true(any(grepl("have been normalised", out)))
  # percentages are consistent between levels
  out <- capture.output(print(ex))
  expect_true(any(grepl("10\\(100%\\)", out)))
})

test_that("BIOM files with a single sample and fewer than 7 taxonomic levels", {
  skip_if_not_installed("biomformat")
  m <- matrix(c(5L, 3L, 1L), ncol = 1, dimnames = list(c("OTU1", "OTU2", "OTU3"), "SampleA"))
  # taxonomy as a list per OTU (like QIIME)
  obs_md <- list(
    OTU1 = list(taxonomy = c("k__Bacteria", "p__A", "c__A")),
    OTU2 = list(taxonomy = c("k__Bacteria", "p__B", "c__B")),
    OTU3 = list(taxonomy = c("k__Archaea", "p__C", "c__C"))
  )
  b <- biomformat::make_biom(m)
  for (i in seq_along(b$rows)) b$rows[[i]]$metadata <- obs_md[[b$rows[[i]]$id]]
  f <- withr::local_tempfile(fileext = ".biom")
  biomformat::write_biom(b, f)
  md <- data.frame(SampleID = "SampleA", x = 1)
  w <- capture_warnings(d <- amp_load(f, metadata = md))
  expect_true(any(grepl("less than 7 levels", w)))
  expect_false(any(grepl("Could not find a column named", w)))
  expect_identical(colnames(d$abund), "SampleA")
  expect_identical(d$tax["OTU1", "Phylum"], "p__A")
  expect_identical(d$tax["OTU1", "Genus"], "")

  # taxonomy split into separate fields
  obs_df <- data.frame(
    taxonomy1 = c("k__Bacteria", "k__Bacteria", "k__Archaea"),
    taxonomy2 = c("p__A", "p__B", "p__C"),
    row.names = rownames(m)
  )
  b2 <- biomformat::make_biom(m, observation_metadata = obs_df)
  f2 <- withr::local_tempfile(fileext = ".biom")
  biomformat::write_biom(b2, f2)
  w <- capture_warnings(d2 <- amp_load(f2, metadata = md))
  expect_true(any(grepl("less than 7 levels", w)))
  expect_identical(d2$tax["OTU2", "Phylum"], "p__B")

  # taxonomy split into separate named fields per observation
  f3 <- withr::local_tempfile(fileext = ".biom")
  writeLines(
    paste0(
      '{"id":null,"format":"Biological Observation Matrix 1.0.0","format_url":"http://biom-format.org",',
      '"type":"OTU table","generated_by":"test","date":"2026-01-01","matrix_type":"dense",',
      '"matrix_element_type":"int","shape":[2,1],',
      '"rows":[{"id":"OTU1","metadata":{"taxonomy1":"k__Bacteria","taxonomy2":"p__A"}},',
      '{"id":"OTU2","metadata":{"taxonomy1":"k__Archaea","taxonomy2":"p__B"}}],',
      '"columns":[{"id":"SampleA","metadata":null}],"data":[[5],[3]]}'
    ),
    f3
  )
  w <- capture_warnings(d3 <- amp_load(f3, metadata = md))
  expect_true(any(grepl("less than 7 levels", w)))
  expect_identical(d3$tax[["Kingdom"]], c("k__Bacteria", "k__Archaea"))
  expect_identical(d3$tax["OTU2", "Phylum"], "p__B")
})
