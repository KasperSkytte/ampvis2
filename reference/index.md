# Package index

## Data and filtering

Functions for loading, exporting and subsetting the data.

- [`amp_load()`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md)
  : Load data for ampvis2 functions
- [`amp_filter_samples()`](https://kasperskytte.github.io/ampvis2/reference/amp_filter_samples.md)
  [`amp_subset_samples()`](https://kasperskytte.github.io/ampvis2/reference/amp_filter_samples.md)
  : Subset ampvis2 objects based on sample metadata
- [`amp_filter_taxa()`](https://kasperskytte.github.io/ampvis2/reference/amp_filter_taxa.md)
  [`amp_subset_taxa()`](https://kasperskytte.github.io/ampvis2/reference/amp_filter_taxa.md)
  : Subset ampvis2 objects based on taxonomy
- [`amp_merge_replicates()`](https://kasperskytte.github.io/ampvis2/reference/amp_merge_replicates.md)
  [`amp_mergereplicates()`](https://kasperskytte.github.io/ampvis2/reference/amp_merge_replicates.md)
  : Merge replicate samples
- [`amp_merge_ampvis2()`](https://kasperskytte.github.io/ampvis2/reference/amp_merge_ampvis2.md)
  : Merge ampvis2 object(s)
- [`amp_import_biom()`](https://kasperskytte.github.io/ampvis2/reference/amp_import_biom.md)
  : (Defunct) Import OTU table from BIOM file
- [`amp_import_usearch()`](https://kasperskytte.github.io/ampvis2/reference/amp_import_usearch.md)
  : (Defunct) Import OTU table from USEARCH pipelines
- [`amp_export_fasta()`](https://kasperskytte.github.io/ampvis2/reference/amp_export_fasta.md)
  : Export raw DNA sequences
- [`amp_export_otutable()`](https://kasperskytte.github.io/ampvis2/reference/amp_export_otutable.md)
  : Export OTU-table
- [`amp_export_long()`](https://kasperskytte.github.io/ampvis2/reference/amp_export_long.md)
  : Transform ampvis2 objects into a long-format data frame

## Summary functions

- [`amp_alphadiv()`](https://kasperskytte.github.io/ampvis2/reference/amp_alphadiv.md)
  [`amp_alpha_diversity()`](https://kasperskytte.github.io/ampvis2/reference/amp_alphadiv.md)
  : Alpha-diversity analysis

## Plotting functions

Functions for visualising amplicon data.

- [`amp_rarecurve()`](https://kasperskytte.github.io/ampvis2/reference/amp_rarecurve.md)
  [`amp_rarefaction_curve()`](https://kasperskytte.github.io/ampvis2/reference/amp_rarecurve.md)
  : Rarefaction curve
- [`amp_octave()`](https://kasperskytte.github.io/ampvis2/reference/amp_octave.md)
  : Octave plot
- [`amp_boxplot()`](https://kasperskytte.github.io/ampvis2/reference/amp_boxplot.md)
  : Boxplot
- [`amp_heatmap()`](https://kasperskytte.github.io/ampvis2/reference/amp_heatmap.md)
  : Heatmap
- [`amp_ordinate()`](https://kasperskytte.github.io/ampvis2/reference/amp_ordinate.md)
  : Ordination plot
- [`amp_timeseries()`](https://kasperskytte.github.io/ampvis2/reference/amp_timeseries.md)
  [`amp_time_series()`](https://kasperskytte.github.io/ampvis2/reference/amp_timeseries.md)
  : Abundance timeseries
- [`amp_venn()`](https://kasperskytte.github.io/ampvis2/reference/amp_venn.md)
  : Venn diagram of core OTUs
- [`amp_core()`](https://kasperskytte.github.io/ampvis2/reference/amp_core.md)
  : Grouped core community analysis
- [`amp_frequency()`](https://kasperskytte.github.io/ampvis2/reference/amp_frequency.md)
  : Frequency plot
- [`amp_otu_network()`](https://kasperskytte.github.io/ampvis2/reference/amp_otu_network.md)
  : Network plot
- [`amp_rankabundance()`](https://kasperskytte.github.io/ampvis2/reference/amp_rankabundance.md)
  [`amp_rank_abundance()`](https://kasperskytte.github.io/ampvis2/reference/amp_rankabundance.md)
  : Rank abundance plot

## Utility functions

Various utility functions that are also used internally in several
ampvis2 functions, but may also be useful in other custom scenarios.

- [`amp_rarefy()`](https://kasperskytte.github.io/ampvis2/reference/amp_rarefy.md)
  : Rarefy ampvis2 object
- [`normaliseTo100()`](https://kasperskytte.github.io/ampvis2/reference/normaliseTo100.md)
  : Normalise read counts to 100, i.e. in percent relative abundance per
  sample
- [`filter_otus()`](https://kasperskytte.github.io/ampvis2/reference/filter_otus.md)
  [`filter_species()`](https://kasperskytte.github.io/ampvis2/reference/filter_otus.md)
  : Filter OTUs by a threshold in percent
- [`aggregate_abund()`](https://kasperskytte.github.io/ampvis2/reference/aggregate_abund.md)
  : Aggregate OTUs to a specific taxonomic level
- [`matchOTUs()`](https://kasperskytte.github.io/ampvis2/reference/matchOTUs.md)
  : Rename OTUs by exact sequence matches from a FASTA file

## Data sets

- [`MiDAS`](https://kasperskytte.github.io/ampvis2/reference/MiDAS.md) :
  MiDAS example data
- [`AalborgWWTPs`](https://kasperskytte.github.io/ampvis2/reference/AalborgWWTPs.md)
  : A subset of the MiDAS example data
- [`example_metadata`](https://kasperskytte.github.io/ampvis2/reference/example_metadata.md)
  : A minimal example of sample metadata
- [`example_otutable`](https://kasperskytte.github.io/ampvis2/reference/example_otutable.md)
  : A minimal example of an OTU-table
- [`example_taxonomy`](https://kasperskytte.github.io/ampvis2/reference/example_taxonomy.md)
  : A minimal example of taxonomy
- [`midasfunctions`](https://kasperskytte.github.io/ampvis2/reference/midasfunctions.md)
  : Functional information about microbes at Genus level
