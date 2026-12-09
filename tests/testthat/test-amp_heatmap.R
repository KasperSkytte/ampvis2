test_that("amp_heatmap returns a ggplot with one tile per taxon and group", {
  expect_error(amp_heatmap(list()), "not in ampvis2 format")
  p <- amp_heatmap(small, group_by = "Plant", tax_show = 5)
  expect_ggplot(p)
  expect_identical(nrow(p$data), 10L)
  expect_false(any(duplicated(p$data[, c("Display", ".Group")])))
  # value labels are rounded by the round argument
  p2 <- amp_heatmap(small, group_by = "Plant", tax_show = 5, round = 2)
  labels <- ggplot2::layer_data(p2, 2)$label
  expect_true(all(grepl("^[0-9]+\\.[0-9]{2}$", labels)))
})

test_that("amp_heatmap uses the chosen measure per group", {
  p <- amp_heatmap(small, group_by = "Plant", tax_aggregate = "Phylum", tax_show = 3, measure = "mean")
  n <- normaliseTo100(small)
  phyla <- rowsum(n$abund, sub("^p__", "", small$tax$Phylum))
  east <- small$metadata$SampleID[small$metadata$Plant == "Aalborg East"]
  expected <- rowMeans(phyla[, east])
  top <- as.character(p$data$Display[p$data$.Group == "Aalborg East"])
  got <- p$data$Abundance[p$data$.Group == "Aalborg East"]
  expect_equal(got, unname(expected[top]))

  p_med <- amp_heatmap(small, group_by = "Plant", tax_aggregate = "Phylum", tax_show = 3, measure = median)
  expect_ggplot(p_med)
})

test_that("amp_heatmap without grouping shows samples", {
  p <- amp_heatmap(small, tax_show = 3)
  expect_ggplot(p)
  expect_setequal(as.character(unique(p$data$.Group)), colnames(small$abund))
})

test_that("amp_heatmap tax_show options", {
  expect_warning(p <- amp_heatmap(small, tax_aggregate = "Phylum", tax_show = 1000), "showing all")
  expect_ggplot(p)
  p <- amp_heatmap(small, tax_aggregate = "Phylum", tax_show = "all")
  expect_identical(length(unique(p$data$Display)), length(unique(small$tax$Phylum)))
  p <- amp_heatmap(small, tax_aggregate = "Phylum", tax_show = c("Chloroflexi", "Actinobacteria"))
  expect_setequal(as.character(unique(p$data$Display)), c("Chloroflexi", "Actinobacteria"))
})

test_that("amp_heatmap with tax_add, tax_class and tax_empty", {
  p <- amp_heatmap(small, group_by = "Plant", tax_aggregate = "Genus", tax_add = "Phylum", tax_show = 5)
  expect_true(all(grepl("; ", p$data$Display)))
  p <- amp_heatmap(small, group_by = "Plant", tax_class = "p__Proteobacteria", tax_show = "all")
  expect_false(any(p$data$Display == "Proteobacteria"))
  expect_ggplot(amp_heatmap(small, group_by = "Plant", tax_aggregate = "Genus", tax_empty = "remove"))
  expect_ggplot(amp_heatmap(small, group_by = "Plant", tax_aggregate = "Genus", tax_empty = "OTU"))
})

test_that("amp_heatmap sorting and ordering", {
  # sort by a group
  p <- amp_heatmap(small, group_by = "Plant", tax_show = 3, sort_by = "Aalborg West")
  west <- p$data[p$data$.Group == "Aalborg West", ]
  expect_identical(
    levels(droplevels(p$data$Display)),
    rev(as.character(west$Display[order(west$Abundance, decreasing = TRUE)]))
  )
  # sort by a sample, also when grouping
  smp <- colnames(small$abund)[1]
  expect_ggplot(amp_heatmap(small, tax_show = 3, sort_by = smp))
  p <- amp_heatmap(small, group_by = "Plant", tax_show = 3, sort_by = smp)
  expect_identical(length(unique(p$data$Display)), 3L)
  expect_error(amp_heatmap(small, sort_by = "nothing"), "among sample names")
  expect_error(amp_heatmap(small, group_by = "Plant", sort_by = "nothing"), "among sample or group names")
  s2 <- small
  s2$metadata$Plant[1] <- colnames(s2$abund)[2]
  expect_error(amp_heatmap(s2, group_by = "Plant", sort_by = colnames(s2$abund)[2]), "both found among samples")

  # order y and x
  p <- amp_heatmap(small, group_by = "Period", tax_show = 3, order_y_by = "Winter")
  expect_ggplot(p)
  ord <- rev(levels(p$data$Display))
  p <- amp_heatmap(small, group_by = "Period", tax_show = 3, order_y_by = rev(ord))
  expect_identical(levels(p$data$Display), rev(ord))
  expect_ggplot(amp_heatmap(small, group_by = "Period", tax_show = 3, order_y_by = "cluster"))
  p <- amp_heatmap(small, group_by = "Period", tax_show = 3, order_x_by = c("Winter", "Summer"))
  expect_identical(levels(p$data$.Group), c("Winter", "Summer"))
  expect_ggplot(amp_heatmap(small, tax_show = 3, order_x_by = "cluster"))
  p <- amp_heatmap(small, tax_aggregate = "Phylum", tax_show = 3, order_x_by = "Chloroflexi")
  expect_ggplot(p)
})

test_that("amp_heatmap normalise_by divides by the chosen group per taxon", {
  p <- amp_heatmap(small, group_by = "Period", tax_show = 4, normalise_by = "Winter")
  expect_true(all(abs(p$data$Abundance[p$data$.Group == "Winter"] - 1) < 1e-12))
  ref <- amp_heatmap(small, group_by = "Period", tax_show = 4)
  merged <- merge(
    ref$data[ref$data$.Group == "Summer", c("Display", "Abundance")],
    ref$data[ref$data$.Group == "Winter", c("Display", "Abundance")],
    by = "Display"
  )
  got <- p$data[p$data$.Group == "Summer", c("Display", "Abundance")]
  got <- got[match(merged$Display, got$Display), ]
  expect_equal(got$Abundance, merged$Abundance.x / merged$Abundance.y)
  expect_error(amp_heatmap(small, tax_show = 3, normalise_by = "nothing"), "not found among group names")
})

test_that("amp_heatmap scale_by, normalise = FALSE and remaining taxa", {
  s2 <- small
  s2$metadata$scale <- 2
  p <- amp_heatmap(s2, normalise = FALSE, scale_by = "scale", tax_show = 3, group_by = "Plant")
  p_ref <- amp_heatmap(small, normalise = FALSE, tax_show = 3, group_by = "Plant")
  expect_equal(sort(p$data$Abundance), sort(p_ref$data$Abundance * 2))

  p <- amp_heatmap(small, group_by = "Plant", tax_show = 3, showRemainingTaxa = TRUE)
  expect_true(any(grepl("^Remaining taxa", p$data$Display)))
  total <- tapply(p$data$Abundance, p$data$.Group, sum)
  expect_equal(as.vector(total), c(100, 100))
})

test_that("amp_heatmap with multiple group_by and facet_by variables", {
  p <- amp_heatmap(small, group_by = c("Plant", "Period"), tax_show = 3)
  expect_ggplot(p)
  expect_identical(length(unique(p$data$.Group)), 4L)

  p <- amp_heatmap(small, group_by = "Plant", facet_by = "Period", tax_show = 3)
  expect_ggplot(p)
  p <- amp_heatmap(small, group_by = c("Plant", "Year"), facet_by = "Period", tax_show = 3, plot_values = TRUE)
  expect_ggplot(p)
  p <- amp_heatmap(small, facet_by = "Period", tax_show = 3)
  expect_ggplot(p)
})

test_that("amp_heatmap plot options", {
  expect_ggplot(amp_heatmap(small, tax_show = 3, plot_values = FALSE))
  expect_ggplot(amp_heatmap(small, tax_show = 3, plot_legendbreaks = c(1, 10)))
  expect_ggplot(amp_heatmap(small, tax_show = 3, color_vector = c("white", "red")))
  expect_ggplot(amp_heatmap(small, tax_show = 3, plot_na = FALSE))
  expect_ggplot(amp_heatmap(small, tax_show = 3, plot_colorscale = "sqrt", min_abundance = NULL, max_abundance = 50))
})

test_that("amp_heatmap textmap", {
  t <- amp_heatmap(small, group_by = "Plant", tax_show = 5, textmap = TRUE)
  expect_s3_class(t, "data.frame")
  expect_identical(dim(t), c(5L, 2L))
  expect_identical(colnames(t), c("Aalborg East", "Aalborg West"))
  p <- amp_heatmap(small, group_by = "Plant", tax_show = 5)
  expect_equal(
    t["Chloroflexi", "Aalborg East"],
    p$data$Abundance[p$data$Display == "Chloroflexi" & p$data$.Group == "Aalborg East"]
  )
})

test_that("amp_heatmap with functional information", {
  fd <- midasfunctions
  expect_error(amp_heatmap(small, plot_functions = TRUE, function_data = fd), "must contain \"Genus\"")
  expect_error(
    amp_heatmap(small, tax_aggregate = "Genus", plot_functions = TRUE, function_data = fd, functions = "nothing"),
    "not found in function_data"
  )
  hf <- amp_heatmap(
    small,
    group_by = "Plant",
    tax_aggregate = "Genus",
    tax_add = "Phylum",
    tax_show = 5,
    plot_functions = TRUE,
    function_data = fd,
    showRemainingTaxa = TRUE
  )
  expect_s3_class(hf, "hmfunplot")
  expect_ggplot(hf$heatmap)
  expect_ggplot(hf$functions)
  expect_identical(attr(hf, "rel_widths"), c(0.75, 0.25))
  skip_if_not_installed("patchwork")
  expect_no_error(print_quietly(hf))

  # textmap with functions
  t <- amp_heatmap(
    small,
    group_by = "Plant",
    tax_aggregate = "Genus",
    tax_show = 5,
    textmap = TRUE,
    plot_functions = TRUE,
    function_data = fd,
    functions = c("Filamentous", "PAO")
  )
  expect_true(all(c("Filamentous", "PAO") %in% colnames(t)))
  expect_identical(nrow(t), 5L)
})

test_that("amp_heatmap fetches and caches function data from the MiDAS field guide", {
  rm(list = ls(.ampvis2_cache), envir = .ampvis2_cache)
  local_mocked_bindings(getMiDASFGData = function() stop("offline"))
  expect_warning(
    hf <- amp_heatmap(small, tax_aggregate = "Genus", tax_show = 3, plot_functions = TRUE),
    "Can't reach the midasfieldguide.org API"
  )
  expect_s3_class(hf, "hmfunplot")
  # cached for the rest of the session, no warning the second time
  expect_no_warning(amp_heatmap(small, tax_aggregate = "Genus", tax_show = 3, plot_functions = TRUE))
  rm(list = ls(.ampvis2_cache), envir = .ampvis2_cache)

  # online
  fg <- list(list(
    name = "Tetrasphaera",
    properties = list(Filamentous = list("In situ" = "Negative", "Other" = "Not Assessed")),
    metabolism = list(PAO = list("In situ" = "Positive", "Other" = "Positive"))
  ))
  local_mocked_bindings(getMiDASFGData = function() fg)
  hf <- amp_heatmap(small, tax_aggregate = "Genus", tax_show = 3, plot_functions = TRUE, functions = c("Filamentous", "PAO"))
  expect_s3_class(hf, "hmfunplot")
  expect_identical(get("midasfg_function_data", envir = .ampvis2_cache)$Genus, "Tetrasphaera")
  rm(list = ls(.ampvis2_cache), envir = .ampvis2_cache)
})

test_that("amp_heatmap functions plot works below Genus level (#164)", {
  fd <- midasfunctions
  # the example data has no species, so add 2 species to each genus
  d <- small
  hasGenus <- nchar(d$tax$Genus) > 3
  d$tax$Species[hasGenus] <- paste0(
    "s__", sub("^g__", "", d$tax$Genus[hasGenus]), " sp", seq_len(sum(hasGenus)) %% 2L + 1L
  )
  for (empty in c("remove", "best")) {
    hf <- amp_heatmap(
      d,
      group_by = "Period",
      normalise = FALSE,
      tax_aggregate = "Species",
      tax_add = "Genus",
      tax_empty = empty,
      tax_show = 15,
      plot_functions = TRUE,
      function_data = fd
    )
    expect_s3_class(hf, "hmfunplot")
    # one row in the functions plot per row in the heatmap, in the same order
    rows <- levels(droplevels(hf$heatmap$data$Display))
    expect_identical(levels(hf$functions$data$Display), rows)
    expect_setequal(as.character(hf$functions$data$Display), rows)
    expect_identical(nrow(hf$functions$data), length(rows) * 6L)
    expect_no_error(ggplot2::ggplot_build(hf$functions))
  }
  # multiple species of the same genus get the functions of the genus
  genera <- extractGenus(rows, c("Genus", "Species"))
  dupGenus <- genera[duplicated(genera) & !is.na(genera) & genera %in% fd$Genus][1]
  skip_if(is.na(dupGenus))
  funs <- hf$functions$data[hf$functions$data$Display %in% rows[genera %in% dupGenus], ]
  funs <- funs[order(funs$Function), ]
  perRow <- tapply(as.character(funs$Value), as.character(funs$Display), paste, collapse = " ")
  expect_length(perRow, sum(genera %in% dupGenus))
  expect_length(unique(perRow), 1L)
})

test_that("amp_heatmap keeps the order of factor levels in the metadata (#169)", {
  d <- small
  d$metadata$Period <- factor(d$metadata$Period, levels = c("Winter", "Summer"))
  d$metadata$Plant <- factor(d$metadata$Plant, levels = c("Aalborg West", "Aalborg East"))
  h <- amp_heatmap(d, group_by = "Period", tax_show = 5)
  expect_identical(levels(h$data$.Group), c("Winter", "Summer"))
  t <- amp_heatmap(d, group_by = "Period", textmap = TRUE, tax_show = 5)
  expect_identical(colnames(t), c("Winter", "Summer"))
  h <- amp_heatmap(d, group_by = c("Plant", "Period"), tax_show = 5)
  expect_identical(
    levels(h$data$.Group),
    c("Aalborg West Winter", "Aalborg West Summer", "Aalborg East Winter", "Aalborg East Summer")
  )
  h <- amp_heatmap(d, group_by = "Period", facet_by = "Plant", plot_values = TRUE, tax_show = 5)
  expect_identical(levels(h$data$.Group), c("Winter", "Summer"))
  expect_identical(levels(droplevels(h$data$Plant)), c("Aalborg West", "Aalborg East"))
  expect_ggplot(h)
})
