test_that("amp_boxplot", {
  expect_error(amp_boxplot(list()), "not in ampvis2 format")
  p <- amp_boxplot(small, tax_show = 5)
  expect_ggplot(p)
  expect_identical(length(unique(p$data$Display)), 5L)
  # one value per sample and taxon
  expect_identical(nrow(p$data), 5L * ncol(small$abund))
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Relative Abundance (%)")

  p <- amp_boxplot(small, group_by = "Plant", tax_show = 3, plot_type = "point", plot_flip = TRUE, plot_log = TRUE, adjust_zero = 0.01)
  expect_ggplot(p)
  expect_identical(nrow(p$data), 3L * ncol(small$abund))
  expect_ggplot(amp_boxplot(small, group_by = c("Plant", "Period"), tax_show = 3, order_group = c("Aalborg West Winter", "Aalborg East Summer")))
  p <- amp_boxplot(small, tax_show = 3, normalise = FALSE)
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Read counts")
  expect_ggplot(amp_boxplot(small, tax_show = "all", tax_aggregate = "Phylum"))
  expect_ggplot(amp_boxplot(small, tax_show = c("Chloroflexi", "Actinobacteria"), tax_aggregate = "Phylum"))
  p <- amp_boxplot(small, tax_aggregate = "Phylum", tax_show = "all", order_y = c("Chloroflexi", "Actinobacteria"))
  expect_setequal(as.character(unique(p$data$Display)), c("Chloroflexi", "Actinobacteria"))
  expect_warning(amp_boxplot(small, tax_aggregate = "Phylum", tax_show = 1000), "showing all")
  expect_ggplot(amp_boxplot(small, tax_show = 3, sort_by = mean, tax_add = "Phylum"))
})

test_that("amp_alphadiv calculates diversity indices", {
  expect_error(amp_alphadiv(list()), "not in ampvis2 format")
  a <- suppressWarnings(amp_alphadiv(small))
  expect_true(all(c("Reads", "uniqueOTUs", "Shannon", "Simpson", "invSimpson") %in% colnames(a)))
  expect_false("RawReads" %in% colnames(a))
  expect_identical(nrow(a), ncol(small$abund))
  # sorted by reads
  expect_false(is.unsorted(a$Reads))
  s1 <- a$SampleID[1]
  expect_equal(a$Shannon[1], vegan::diversity(small$abund[, s1], index = "shannon"))
  expect_equal(a$uniqueOTUs[1], sum(small$abund[, s1] > 0))

  # measure names are case insensitive
  a <- suppressWarnings(amp_alphadiv(small, measure = c("Shannon", "UNIQUEOTUS")))
  expect_true(all(c("Shannon", "uniqueOTUs") %in% colnames(a)))
  expect_false("Simpson" %in% colnames(a))
  expect_warning(a <- amp_alphadiv(small, measure = "nothing"), "not recognised")
  expect_true(all(c("Shannon", "Simpson") %in% colnames(a)))

  # richness and rarefy
  reads <- colSums(small$abund)
  a <- suppressWarnings(suppressMessages(amp_alphadiv(small, richness = TRUE, rarefy = min(reads))))
  expect_true(all(c("Chao1", "ACE", "RawReads") %in% colnames(a)))
  expect_true(all(a$Reads == min(reads)))

  # one sample
  one <- suppressMessages(amp_filter_samples(small, SampleID == colnames(small$abund)[1]))
  a <- suppressWarnings(amp_alphadiv(one, measure = c("shannon", "simpson", "invsimpson")))
  expect_identical(nrow(a), 1L)

  # singleton warning
  nosingletons <- small
  nosingletons$abund[nosingletons$abund == 1] <- 2
  expect_warning(amp_alphadiv(nosingletons, measure = "shannon"), "does not have\nany singletons")

  # plots
  p <- suppressWarnings(amp_alphadiv(small, plot = TRUE))
  expect_ggplot(p)
  p <- suppressWarnings(amp_alphadiv(small, measure = "shannon", plot = TRUE, plot_scatter = TRUE, plot_group_by = "Plant"))
  expect_ggplot(p)
  expect_setequal(as.character(unique(ggplot2::layer_data(p)$x)), c("1", "2"))
  expect_identical(amp_alpha_diversity, amp_alphadiv)
})

test_that("amp_core", {
  expect_error(amp_core(list(), "Plant"), "not in ampvis2 format")
  cp <- amp_core(small, group_by = "SampleID")
  expect_s3_class(cp, "coreplot")
  expect_ggplot(cp$mainplot)
  expect_ggplot(cp$marginplot_x)
  expect_ggplot(cp$marginplot_y)
  expect_s3_class(cp$data, "data.table")
  expect_true(all(cp$data$nCore <= cp$data$nObs))
  expect_equal(max(cp$data$nObs), ncol(small$abund))

  p <- amp_core(small, group_by = "Plant", margin_plots = "none")
  expect_ggplot(p)
  cp <- amp_core(small, group_by = "Plant", margin_plots = "x", margin_plot_values_size = 0)
  expect_null(cp$marginplot_y)
  cp2 <- amp_core(small, group_by = "Plant", margin_plots = "y", core_pct = 50)
  expect_null(cp2$marginplot_x)
  skip_if_not_installed("patchwork")
  expect_no_error(print_quietly(cp))
  expect_no_error(print_quietly(cp2))
  expect_no_error(print_quietly(amp_core(small, group_by = "Plant")))
})

test_that("amp_frequency", {
  expect_error(amp_frequency(list()), "not in ampvis2 format")
  # the first metadata column is used for sample names in the default group_by
  s2 <- small
  colnames(s2$metadata)[1] <- "Sample"
  res <- amp_frequency(s2, detailed_output = TRUE)
  expect_ggplot(res$plot)
  expect_identical(nrow(res$data), sum(rowSums(small$abund) > 0))
  expect_true(all(res$data$Frequency <= ncol(small$abund)))
  # frequencies are counts of groups, not samples
  res <- amp_frequency(small, group_by = "Plant", detailed_output = TRUE)
  expect_true(all(res$data$Frequency %in% 1:2))
  expect_equal(sum(res$data$Percent), 100)
  otu <- rownames(small$abund)[1]
  expect_identical(res$data$Frequency[res$data$OTU == otu], 2L)

  p <- amp_frequency(small, group_by = c("Plant", "Period"), weight = FALSE, tax_aggregate = "Genus")
  expect_ggplot(p)
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Number of taxa (Genus level)")
  expect_warning(
    p <- amp_frequency(small, group_by = "Plant", tax_aggregate = c("Phylum", "Genus")),
    "using only the lowest taxonomic level: Genus"
  )
  expect_ggplot(p)
  p <- amp_frequency(small, group_by = "Plant", weight = FALSE)
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Number of OTUs")
  p <- amp_frequency(small, group_by = "Plant", normalise = FALSE)
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Read counts")
})

test_that("amp_octave", {
  expect_error(amp_octave(list()), "not in ampvis2 format")
  expect_error(amp_octave(normaliseTo100(small)), "only be used with read counts")
  p <- amp_octave(small, num_threads = 1L)
  expect_ggplot(p)
  # all OTUs with reads are counted once per sample
  expect_identical(
    sum(p$data$nTaxa),
    sum(small$abund > 0)
  )
  expect_identical(levels(p$data$bin)[1:3], c("1", "2", "4"))
  bins <- 2^floor(log2(small$abund[, 1][small$abund[, 1] > 0]))
  got <- p$data[p$data$group == small$metadata[1, 1] & p$data$nTaxa > 0, ]
  expect_equal(
    sort(got$nTaxa),
    sort(as.integer(table(bins)))
  )

  # very large counts are not dropped
  big <- small
  big$abund[1, 1] <- 5e6
  p <- amp_octave(big, group_by = NULL, num_threads = 1L)
  expect_identical(sum(p$data$nTaxa), sum(rowSums(big$abund) > 0))

  # grouping
  p <- amp_octave(small, group_by = c("Plant", "Period"), scales = "free_y", tax_aggregate = "Genus")
  expect_ggplot(p)
  expect_identical(length(unique(p$data$group)), 4L)
  expect_ggplot(amp_octave(small, group_by = "Plant", num_threads = 0))
  expect_warning(amp_octave(small, tax_aggregate = c("Phylum", "Genus")), "using only the lowest")
  expect_error(amp_octave(small, group_by = "nothing"), "not found in the sample metadata")
  expect_error(amp_octave(small, group_by = 100L), "not found in the sample metadata")

  # metadata order differs from abund
  s2 <- small
  s2$metadata <- s2$metadata[rev(seq_len(nrow(s2$metadata))), ]
  expect_warning(amp_octave(s2), "reordering read counts table")
  s2$metadata <- s2$metadata[-1, ]
  expect_error(amp_octave(s2), "do not match")

  # data.table threads are restored
  before <- data.table::getDTthreads()
  amp_octave(small, num_threads = 1L)
  expect_identical(data.table::getDTthreads(), before)
})

test_that("amp_otu_network", {
  skip_if_not_installed("GGally")
  skip_if_not_installed("network")
  skip_if_not_installed("sna")
  expect_error(amp_otu_network(list()), "not in ampvis2 format")
  p <- suppressMessages(amp_otu_network(small, tax_show = 5))
  expect_ggplot(p)
  # samples and taxa are distinguished
  expect_setequal(unique(p$data$color), c("Sample", "Taxa"))
  expect_identical(sum(p$data$color == "Taxa"), 5L)

  p <- suppressMessages(amp_otu_network(small, color_by = "Plant", tax_show = 5, min_abundance = 1, normalise = FALSE))
  expect_ggplot(p)
  expect_setequal(unique(p$data$color), c("Aalborg East", "Aalborg West", "Taxa"))
  # the vertex types match the metadata
  vs <- p$data[p$data$color != "Taxa", ]
  expect_true(all(vs$color == small$metadata$Plant[match(vs$label, small$metadata$SampleID)]))
  expect_ggplot(suppressMessages(amp_otu_network(small, tax_show = 1000, tax_aggregate = "Genus", tax_add = "Phylum")))
})

test_that("amp_rankabundance", {
  expect_error(amp_rankabundance(list(), "Plant"), "not in ampvis2 format")
  p <- amp_rankabundance(small, group_by = "Plant")
  expect_ggplot(p)
  d <- p$data
  # cumulative proportions are monotonic and end at 100 within each group
  for (g in unique(d$Plant)) {
    dg <- d[d$Plant == g, ]
    dg <- dg[order(dg$rank), ]
    expect_false(is.unsorted(dg$cumProp))
    expect_equal(max(dg$cumProp), 100)
    expect_identical(dg$rank, seq_len(nrow(dg)))
    expect_false(is.unsorted(rev(dg$groupSum)))
  }
  expect_ggplot(amp_rankabundance(small, group_by = "Plant", showSD = FALSE, log10_x = FALSE))
  p <- amp_rankabundance(small, group_by = c("Plant", "Period"))
  expect_ggplot(p)
  expect_identical(length(unique(p$data$.Group)), 4L)
  expect_identical(amp_rank_abundance, amp_rankabundance)
})

test_that("amp_rarecurve", {
  expect_error(amp_rarecurve(list()), "not in ampvis2 format")
  expect_error(amp_rarecurve(small, stepsize = 1e9), "too high")
  # vegan::rarefy() warns about missing singletons in the test data
  p <- suppressWarnings(amp_rarecurve(small, stepsize = 2000))
  expect_ggplot(p)
  # the curves end at the total number of reads and OTUs of each sample
  last <- do.call(rbind, lapply(split(p$data, p$data$SampleID), function(x) x[which.max(x$Reads), ]))
  expect_equal(last[colnames(small$abund), "Reads"], unname(colSums(small$abund)))
  expect_equal(last[colnames(small$abund), "Species"], unname(colSums(small$abund > 0)))

  expect_ggplot(suppressWarnings(amp_rarecurve(small, stepsize = 2000, color_by = "Plant", facet_by = "Period", facet_scales = "free")))
  d <- small
  d$abund[, 1] <- 0
  expect_ggplot(suppressWarnings(amp_rarecurve(d, stepsize = 2000)))
  expect_error(amp_rarecurve(normaliseTo100(small), stepsize = 1), "only integers")
  expect_identical(amp_rarefaction_curve, amp_rarecurve)
})

test_that("amp_timeseries", {
  withr::local_timezone("UTC")
  skip_if_not_installed("lubridate")
  expect_error(amp_timeseries(list()), "not in ampvis2 format")
  # one plant, no duplicate dates
  east <- suppressMessages(amp_filter_samples(small, Plant == "Aalborg East"))
  expect_message(p <- amp_timeseries(east, tax_show = 3), "assuming the column \"Date\"")
  expect_ggplot(p)
  expect_identical(nrow(p$data), 3L * ncol(east$abund))

  p <- amp_timeseries(small, time_variable = "Date", group_by = "Plant", tax_aggregate = "Genus", tax_show = 3)
  expect_ggplot(p)
  expect_ggplot(amp_timeseries(small, time_variable = "Date", group_by = "Plant", tax_aggregate = "Genus", tax_show = 3, split = TRUE))
  expect_ggplot(amp_timeseries(east, time_variable = "Date", tax_aggregate = "Phylum", tax_show = 3, split = TRUE, scales = "fixed"))
  expect_ggplot(amp_timeseries(small, time_variable = "Date", group_by = c("Plant", "Period"), tax_aggregate = "Phylum", tax_show = 2))
  p <- amp_timeseries(east, time_variable = "Date", tax_aggregate = "Phylum", tax_show = "all", normalise = FALSE)
  expect_identical(p$labels$y %||% ggplot2::get_labs(p)$y, "Read counts")
  expect_ggplot(amp_timeseries(east, time_variable = "Date", tax_aggregate = "Phylum", tax_show = c("Chloroflexi", "Actinobacteria")))
  expect_ggplot(amp_timeseries(east, time_variable = "Date", tax_aggregate = "Phylum", tax_show = "Chloroflexi"))
  expect_ggplot(amp_timeseries(east, time_variable = "Date", tax_aggregate = "Phylum", tax_show = 1000))

  # duplicate dates are averaged
  expect_warning(
    p <- amp_timeseries(small, time_variable = "Date", tax_aggregate = "Phylum", tax_show = 2),
    "Duplicate dates"
  )
  expect_ggplot(p)
  expect_false(any(duplicated(p$data[, c("Date", "Phylum")])))

  # no date column
  d <- east
  d$metadata$Date <- as.character(d$metadata$Date)
  expect_error(amp_timeseries(d), "valid date column")
  # dates as text can be converted
  expect_ggplot(amp_timeseries(d, time_variable = "Date", tax_show = 2))

  p <- amp_timeseries(small, time_variable = "Date", group_by = "Plant", tax_aggregate = "Phylum", tax_show = 2, plotly = TRUE)
  expect_s3_class(p, "plotly")
  expect_identical(amp_time_series, amp_timeseries)
})

test_that("amp_venn", {
  expect_error(amp_venn(list()), "not in ampvis2 format")
  v <- amp_venn(small, detailed_output = TRUE, cut_f = 50)
  expect_ggplot(v$plot)
  expect_identical(names(v), c("plot", "Core", "Noncore", "Otutable"))
  expect_setequal(c(v$Core, v$Noncore), rownames(small$abund))
  # OTU names in the Otutable match the abundances
  expect_equal(
    unlist(v$Otutable[v$Otutable$OTU == rownames(small$abund)[1], colnames(small$abund)]),
    unlist(normaliseTo100(small)$abund[1, ]),
    ignore_attr = TRUE
  )

  v <- amp_venn(small, group_by = "Plant", detailed_output = TRUE, cut_a = 0.01)
  expect_ggplot(v$plot)
  expect_true(all(c("Aalborg East", "Aalborg West", "Core") %in% names(v)))
  expect_setequal(unlist(v[c("Aalborg East", "Aalborg West", "Core", "Noncore")]), rownames(small$abund))

  d <- small
  d$metadata$G3 <- rep(c("A", "B", "C", "A"), 4)
  v <- amp_venn(d, group_by = "G3", detailed_output = TRUE, normalise = FALSE, cut_a = 0)
  expect_ggplot(v$plot)
  expect_true(all(c("Core", "A_B", "A_C", "B_C", "A", "B", "C") %in% names(v)))
  expect_ggplot(amp_venn(d, group_by = "G3"))

  d$metadata$G4 <- rep(c("A", "B", "C", "D"), 4)
  expect_error(amp_venn(d, group_by = "G4"), "Only up to 3 different groups")

  # taxonomy in another order than the abundance table
  d <- small
  d$tax <- d$tax[rev(seq_len(nrow(d$tax))), ]
  v1 <- amp_venn(small, detailed_output = TRUE)
  v2 <- amp_venn(d, detailed_output = TRUE)
  expect_setequal(v1$Core, v2$Core)
  expect_identical(v2$Otutable$OTU, rownames(d$abund))
})

test_that("deprecated functions are defunct", {
  expect_error(amp_import_usearch(), "defunct")
  expect_error(amp_import_biom(), "defunct")
})

test_that(".onAttach prints version information only in interactive sessions", {
  withr::local_options(scipen = getOption("scipen"))
  threads <- data.table::getDTthreads()
  withr::defer(data.table::setDTthreads(threads))
  local_mocked_bindings(is_interactive = function() FALSE)
  expect_null(.onAttach(NULL, "ampvis2"))
  local_mocked_bindings(is_interactive = function() TRUE)
  attach_msg <- function() paste(capture_messages(.onAttach(NULL, "ampvis2")), collapse = "")
  local_mocked_bindings(read_remote_description = function(url) c("Package: ampvis2", "Version: 9999.0.0"))
  expect_match(attach_msg(), "newer version 9999.0.0 available")
  # versions are compared as versions, not as text
  local_mocked_bindings(read_remote_description = function(url) "Version: 0.10.0")
  expect_match(attach_msg(), "up to date")
  # fx 2.8.12 is newer than 2.8.9, even though "2.8.12" < "2.8.9" as text
  local_mocked_bindings(packageVersion = function(pkg, ...) package_version("2.8.12"))
  local_mocked_bindings(read_remote_description = function(url) "Version: 2.8.9")
  expect_match(attach_msg(), "This is ampvis2 version 2.8.12 (up to date).", fixed = TRUE)
  # and 2.10.0 is newer than 2.8.12, even though "2.10.0" < "2.8.12" as text
  local_mocked_bindings(read_remote_description = function(url) "Version: 2.10.0")
  expect_match(attach_msg(), "newer version 2.10.0 available", fixed = TRUE)
  local_mocked_bindings(read_remote_description = function(url) stop("offline"))
  expect_warning(suppressMessages(.onAttach(NULL, "ampvis2")), "Can't reach GitHub")
  local_mocked_bindings(read_remote_description = function(url) {
    warning("cannot open URL")
    "Version: 0.0.1"
  })
  expect_warning(suppressMessages(.onAttach(NULL, "ampvis2")), "Can't reach GitHub")
})

test_that("read_remote_description reads lines", {
  f <- withr::local_tempfile()
  writeLines(c("Version: 1.0.0"), f)
  expect_identical(read_remote_description(f), "Version: 1.0.0")
  expect_identical(is_interactive(), interactive())
})

test_that("plots keep the order of factor levels in the metadata (#169)", {
  d <- small
  d$metadata$Period <- factor(d$metadata$Period, levels = c("Winter", "Summer"))
  d$metadata$Plant <- factor(d$metadata$Plant, levels = c("Aalborg West", "Aalborg East"))
  b <- amp_boxplot(d, group_by = "Period")
  expect_identical(levels(b$data$.Group), c("Winter", "Summer"))
  b <- amp_boxplot(d, group_by = c("Plant", "Period"))
  expect_identical(
    levels(b$data$.Group),
    c("Aalborg West Winter", "Aalborg West Summer", "Aalborg East Winter", "Aalborg East Summer")
  )
  r <- amp_rank_abundance(d, group_by = "Period")
  expect_identical(levels(r$data$.Group), c("Winter", "Summer"))
  withr::local_timezone("UTC")
  skip_if_not_installed("lubridate")
  t <- suppressWarnings(amp_timeseries(d, time_variable = "Date", group_by = "Plant", tax_show = 3))
  expect_identical(levels(t$data$.Group), c("Aalborg West", "Aalborg East"))
})
