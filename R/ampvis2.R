#' @title \code{ampvis2} package
#' @description \code{ampvis2} is an R-package to conveniently visualise and analyse 16S rRNA amplicon data in different ways.
#' @details Please use the online documentation webpage at \href{https://kasperskytte.github.io/ampvis2/}{https://kasperskytte.github.io/ampvis2}
#' @docType package
#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"

NULL
## quiets concerns of R CMD check re: the .'s that appear in pipelines
# and the column names used with non-standard evaluation in data.table/dplyr/ggplot2
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".", ".Group", ".N", ".SD", ".rel_abund", "..core_pct", ":=",
    "Abundance", "Class", "Core", "Display", "Family", "Freq", "Frequency",
    "Function", "GRP", "Genus", "Kingdom", "Mean", "OTU", "OTUprop", "Order",
    "Percent", "Phylum", "Sample", "SampleID", "SeqID", "Shared", "Species",
    "Sum", "Total", "Value", "axis", "bin", "core", "count", "cumOTUprop",
    "cumProp", "cx", "cy", "eigenvalues", "group", "groupSum", "i.name", "nCore",
    "nCoreSum", "nOTUs", "nObs", "nObsSum", "nTaxa", "name", "prop", "pval",
    "totalReads", "value", "x", "y"
  ))
}
