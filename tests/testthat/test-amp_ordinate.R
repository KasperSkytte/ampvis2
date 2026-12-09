ord <- function(...) suppressMessages(amp_ordinate(small, filter_species = 0.5, ...))

test_that("amp_ordinate input checks", {
  expect_error(amp_ordinate(list()), "not in ampvis2 format")
  expect_error(ord(type = "nothing"), "type must be one of")
  expect_error(ord(species_plotly = TRUE, sample_plotly = "all"), "plotly for both")
  two <- suppressMessages(amp_filter_samples(small, SampleID %in% colnames(small$abund)[1:2]))
  expect_error(amp_ordinate(two), "2 or fewer samples")
  expect_error(ord(type = "rda"), "constrain must be provided")
  expect_error(ord(type = "cca"), "constrain must be provided")
  expect_error(ord(type = "pcoa", species_plot = TRUE), "No speciesscores available")
  expect_error(ord(type = "nmds", distmeasure = "nothing"), "Valid distance measures for nMDS")
  expect_error(ord(type = "pcoa", distmeasure = "nothing"), "Valid distance measures for PCoA")
  expect_error(ord(type = "nmds", distmeasure = "none"), "must be of class \"dist\"")
  expect_error(ord(type = "pcoa", distmeasure = "none"), "must be of class \"dist\"")
  expect_error(ord(sample_colorframe = TRUE), "requires a variable")
  expect_error(ord(sample_spider = TRUE), "requires sample_color_by")
  expect_error(ord(type = "pcoa", species_nlabels = 2), "not available")
})

test_that("amp_ordinate unconstrained eigenvalue methods", {
  for (type in c("PCA", "CA", "pcoa", "mmds")) {
    res <- ord(type = type, detailed_output = TRUE, sample_color_by = "Plant")
    expect_ggplot(res$plot)
    expect_ggplot(res$screeplot)
    expect_s3_class(res$figcaption, "figcaption")
    expect_identical(nrow(res$dsites), ncol(small$abund))
    expect_match(res$plot$labels$x %||% ggplot2::get_labs(res$plot)$x, "%\\]$")
  }
})

test_that("amp_ordinate caption reports samples and OTUs correctly", {
  res <- ord(detailed_output = TRUE)
  nOTUs <- nrow(suppressMessages(filter_otus(small, 0.5))$abund)
  expect_match(res$figcaption, paste0("of ", ncol(small$abund), " samples and ", nOTUs, " OTUs"))
  expect_match(res$figcaption, "hellinger transformation")
  expect_match(res$figcaption, "References")
})

test_that("amp_ordinate distance based methods and distances", {
  for (dm in c("bray", "jaccard", "euclidean", "jsd", "unifrac", "wunifrac", "chisq")) {
    res <- ord(type = "pcoa", distmeasure = dm, transform = "none", detailed_output = TRUE)
    expect_ggplot(res$plot)
    expect_false(grepl("based on the  of", res$figcaption, fixed = TRUE))
  }
  res <- ord(type = "pcoa", distmeasure = "jsd", transform = "none", detailed_output = TRUE)
  expect_match(res$figcaption, "Jensen-Shannon")
  res <- ord(type = "pcoa", distmeasure = "chisq", transform = "none", detailed_output = TRUE)
  expect_match(res$figcaption, "chisq distance measure")
  res <- ord(type = "pcoa", distmeasure = "unifrac", transform = "none", detailed_output = TRUE)
  expect_match(res$figcaption, "Lozupone")

  res <- ord(type = "nmds", distmeasure = "bray", transform = "none", detailed_output = TRUE, sample_color_by = "Plant")
  expect_ggplot(res$plot)
  expect_null(res$screeplot)
  expect_match(res$figcaption, "Bray-Curtis")

  # nMDS species scores
  res <- ord(type = "nmds", transform = "none", species_plot = TRUE, species_nlabels = 2, detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_false(is.null(res$dspecies))
})

test_that("amp_ordinate with a custom distance matrix", {
  d <- small
  d$abund <- vegan::vegdist(t(d$abund))
  res <- amp_ordinate(d, type = "pcoa", filter_species = 0, transform = "none", distmeasure = "none", detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_match(res$figcaption, paste0("of ", ncol(small$abund), " samples\\."))
  res <- amp_ordinate(d, type = "nmds", filter_species = 0, transform = "none", distmeasure = "none")
  expect_ggplot(res)
})

test_that("amp_ordinate constrained methods", {
  for (type in c("rda", "cca")) {
    # one constraining variable with two levels (rank 1)
    res <- ord(type = type, constrain = "Plant", detailed_output = TRUE, sample_color_by = "Plant")
    expect_ggplot(res$plot)
    expect_ggplot(res$screeplot)
    expect_match(res$figcaption, "constrained to the \"Plant\" variable")
    # higher rank
    res <- ord(type = type, constrain = c("Plant", "Period"), detailed_output = TRUE)
    expect_ggplot(res$plot)
    expect_match(res$figcaption, "variables: Plant\\+Period")
    res <- ord(type = type, constrain = "Date", detailed_output = TRUE, species_plot = TRUE, species_nlabels = 3)
    expect_ggplot(res$plot)
  }
})

test_that("amp_ordinate DCA", {
  res <- ord(type = "dca", detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_false(grepl("distance measure", res$figcaption))
})

test_that("amp_ordinate transformations", {
  for (tr in c("none", "sqrt", "total", "max", "freq", "normalize", "range", "standardize", "pa", "chi.square", "log")) {
    res <- ord(transform = tr, detailed_output = TRUE)
    expect_ggplot(res$plot)
  }
  expect_match(ord(transform = "sqrt", detailed_output = TRUE)$figcaption, "square-root")
  expect_match(ord(transform = "none", detailed_output = TRUE)$figcaption, "No initial data transformation")
  expect_match(ord(transform = "log", detailed_output = TRUE)$figcaption, "Anderson")
})

test_that("amp_ordinate sample aesthetics", {
  expect_ggplot(ord(sample_shape_by = "Period"))
  expect_ggplot(ord(sample_shape_by = "Period", sample_color_by = "Plant"))
  p <- ord(sample_color_by = "Period", sample_color_order = c("Winter", "Summer"))
  expect_identical(levels(p$data$Period), c("Winter", "Summer"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_colorframe = TRUE, sample_colorframe_label = "Plant"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_colorframe = "Period"))
  expect_ggplot(ord(sample_colorframe = "Plant"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_colorframe_label = "Plant", repel_labels = FALSE))
  expect_ggplot(ord(sample_label_by = "SampleID"))
  expect_ggplot(ord(sample_label_by = "SampleID", repel_labels = FALSE))
  expect_ggplot(ord(sample_trajectory = "Date"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_trajectory = "Date", sample_trajectory_group = "Plant"))
  expect_ggplot(ord(print_caption = FALSE, sample_point_size = 4, opacity = 0.5))
  expect_output(ord(print_caption = TRUE), "Auto-generated figure caption")
})

test_that("amp_ordinate spider plots", {
  p <- ord(sample_color_by = "Plant", sample_spider = TRUE)
  expect_ggplot(p)
  # one segment per sample
  seg <- ggplot2::layer_data(p, 1)
  expect_identical(nrow(seg), ncol(small$abund))
  expect_ggplot(ord(sample_spider = "Plant"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_spider = "Period"))
  expect_ggplot(ord(sample_color_by = "Plant", sample_colorframe = "Period", sample_spider = TRUE))
})

test_that("amp_ordinate species points and labels", {
  expect_ggplot(ord(species_plot = TRUE))
  expect_ggplot(ord(species_plot = TRUE, species_nlabels = 3, species_rescale = TRUE))
  expect_ggplot(ord(species_plot = TRUE, species_nlabels = 3, repel_labels = FALSE))
  # more labels than species
  expect_ggplot(ord(species_plot = TRUE, species_nlabels = 10000))
  res <- ord(species_plot = TRUE, detailed_output = TRUE)
  expect_identical(nrow(res$dspecies), nrow(suppressMessages(filter_otus(small, 0.5))$abund))
})

test_that("amp_ordinate envfit", {
  res <- ord(envfit_factor = "Plant", envfit_signif_level = 1, detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_s3_class(res$evf_factor_model, "envfit")
  expect_ggplot(ord(envfit_factor = "Plant", envfit_signif_level = 1, repel_labels = FALSE))
  expect_warning(ord(envfit_factor = "Plant", envfit_signif_level = 0), "No environmental variables fit")

  d <- small
  d$metadata$num <- seq_len(nrow(d$metadata))
  res <- suppressMessages(amp_ordinate(d, filter_species = 0.5, envfit_numeric = "num", envfit_signif_level = 1, detailed_output = TRUE))
  expect_ggplot(res$plot)
  expect_s3_class(res$evf_numeric_model, "envfit")
  expect_warning(
    suppressMessages(amp_ordinate(d, filter_species = 0.5, envfit_numeric = "num", envfit_signif_level = 0)),
    "No environmental variables fit"
  )
})

test_that("amp_ordinate interactive plots", {
  p <- ord(sample_color_by = "Plant", sample_plotly = "all")
  expect_s3_class(p, "plotly")
  p <- ord(sample_color_by = "Plant", sample_plotly = c("SampleID", "Period"))
  expect_s3_class(p, "plotly")
  # hover text matches the sample of each point
  built <- plotly::plotly_build(p)
  texts <- unlist(lapply(built$x$data, `[[`, "text"))
  expect_true(all(grepl("SampleID: 16SAMP", texts[grepl("SampleID", texts)])))
  p <- ord(species_plot = TRUE, species_plotly = TRUE)
  expect_s3_class(p, "plotly")
})

test_that("print.figcaption prints the caption", {
  res <- ord(detailed_output = TRUE)
  out <- capture.output(print(res$figcaption))
  expect_true(any(grepl("Auto-generated figure caption \\(start\\)", out)))
  expect_true(any(grepl("Principal Components Analysis", out)))
})

test_that("amp_ordinate captions for all distance measures and transformations", {
  for (dm in c("manhattan", "canberra", "clark", "kulczynski", "gower", "altGower", "morisita", "horn", "mountford", "raup", "binomial", "chao", "cao")) {
    res <- suppressWarnings(ord(type = "pcoa", distmeasure = dm, transform = "none", detailed_output = TRUE))
    expect_ggplot(res$plot)
    expect_false(grepl("based on the  of", res$figcaption, fixed = TRUE))
  }
  for (tr in c("rank", "rrank", "frequency")) {
    res <- ord(transform = tr, detailed_output = TRUE)
    expect_ggplot(res$plot)
  }
  expect_match(ord(transform = "rank", detailed_output = TRUE)$figcaption, "increasing ranks")
})

test_that("amp_ordinate screeplot with few axes and nMDS without species scores", {
  few <- suppressMessages(amp_filter_samples(small, SampleID %in% colnames(small$abund)[1:6]))
  res <- suppressMessages(amp_ordinate(few, type = "pcoa", detailed_output = TRUE))
  expect_ggplot(res$screeplot)
  expect_identical(nrow(res$screeplot$data), 5L)

  d <- small
  d$abund <- vegan::vegdist(t(d$abund))
  expect_error(
    amp_ordinate(d, type = "nmds", filter_species = 0, transform = "none", distmeasure = "none", species_plot = TRUE),
    "Speciesscores are not available"
  )
})

test_that("amp_ordinate nMDS on many samples messages", {
  set.seed(3)
  ab <- small$abund[1:40, ]
  ab <- do.call(cbind, lapply(1:7, function(i) ab + matrix(stats::rpois(length(as.matrix(ab)), 5), nrow(ab))))
  colnames(ab) <- paste0("S", seq_len(ncol(ab)))
  md <- data.frame(SampleID = colnames(ab), Group = rep(c("a", "b"), length.out = ncol(ab)))
  big <- amp_load(cbind(ab, small$tax[1:40, ]), md)
  expect_message(
    amp_ordinate(big, type = "nmds", filter_species = 0, transform = "none", trymax = 2),
    "more than 100 samples"
  )
})

test_that("amp_ordinate caption for the Mahalanobis distance", {
  res <- ord(type = "pcoa", distmeasure = "mahalanobis", transform = "none", detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_match(res$figcaption, "Mahalanobis distance measure")
  expect_match(res$figcaption, "Mahalanobis, PC (1936)", fixed = TRUE)
})

test_that("amp_ordinate screeplot shows at most 10 constrained and 10 unconstrained axes", {
  east <- amp_filter_samples(AalborgWWTPs, Plant == "Aalborg East", normalise = FALSE)
  res <- suppressMessages(
    amp_ordinate(east, filter_species = 0.5, type = "rda", constrain = c("Year", "Period"), detailed_output = TRUE)
  )
  expect_ggplot(res$screeplot)
  expect_identical(nrow(res$screeplot$data), 20L)
})

test_that("nMDS species scores are within the samples and the most abundant are labelled (#184)", {
  set.seed(1)
  res <- suppressMessages(amp_ordinate(small, type = "nmds", distmeasure = "bray", filter_species = 0, species_plot = TRUE, species_nlabels = 10, detailed_output = TRUE))
  expect_ggplot(res$plot)
  for (axis in c("NMDS1", "NMDS2")) {
    expect_true(all(res$dspecies[[axis]] >= min(res$dsites[[axis]]) - 1e-8))
    expect_true(all(res$dspecies[[axis]] <= max(res$dsites[[axis]]) + 1e-8))
  }
  # mean relative abundance
  totals <- rowMeans(sweep(small$abund, 2, colSums(small$abund), "/"))
  totals <- totals[totals > 0]
  expect_setequal(res$dspecies$OTU, names(totals))
  expect_identical(utils::head(res$dspecies$OTU, 10), names(sort(totals, decreasing = TRUE))[1:10])
  labels <- ggplot2::ggplot_build(res$plot)$data
  expect_true(any(vapply(labels, nrow, integer(1)) == 10L))
})
