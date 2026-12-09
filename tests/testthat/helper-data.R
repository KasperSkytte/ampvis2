# Small test data sets shared by all tests.
# Built from the bundled AalborgWWTPs data set to keep the tests fast.

make_small_data <- function(n_otus = 150L, with_tree = TRUE, with_refseq = TRUE) {
  md <- AalborgWWTPs$metadata
  md <- md[md$Period %in% c("Summer", "Winter"), , drop = FALSE]
  md <- md[order(md$Plant, md$Period, md$Date), , drop = FALSE]
  # 4 samples from each combination of plant and period, 16 samples in total
  md <- do.call(rbind, lapply(split(md, paste(md$Plant, md$Period)), utils::head, 4L))
  rownames(md) <- md$SampleID

  abund <- AalborgWWTPs$abund[, md$SampleID, drop = FALSE]
  top <- names(sort(rowSums(abund), decreasing = TRUE))[seq_len(n_otus)]
  otutable <- cbind(abund[top, , drop = FALSE], AalborgWWTPs$tax[top, , drop = FALSE])

  tree <- NULL
  if (isTRUE(with_tree)) {
    set.seed(1)
    tree <- ape::rtree(length(top), tip.label = sample(top))
  }
  fasta <- NULL
  if (isTRUE(with_refseq)) {
    set.seed(2)
    seqs <- lapply(seq_along(top), function(i) sample(c("a", "c", "g", "t"), 60L, replace = TRUE))
    names(seqs) <- top
    fasta <- ape::as.DNAbin(seqs)
  }
  amp_load(
    otutable = otutable,
    metadata = md,
    tree = tree,
    fasta = fasta
  )
}

small <- make_small_data()

# the minimal example data
ex <- amp_load(
  otutable = example_otutable,
  metadata = example_metadata
)

# check that a ggplot can actually be rendered without errors
expect_ggplot <- function(p) {
  testthat::expect_true(ggplot2::is_ggplot(p))
  testthat::expect_no_error(ggplot2::ggplot_build(p))
  invisible(p)
}

# render any printable object to a null device
print_quietly <- function(x) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  utils::capture.output(print(x))
}
