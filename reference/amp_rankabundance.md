# Rank abundance plot

Generates a rank abundance curve (rank abundance vs cumulative read
abundance), optionally with standard deviation from mean intervals.

## Usage

``` r
amp_rankabundance(data, group_by, showSD = TRUE, log10_x = TRUE)

amp_rank_abundance(data, group_by, showSD = TRUE, log10_x = TRUE)
```

## Arguments

- data:

  (*required*) Data list as loaded with
  [`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md).

- group_by:

  (*required*) Group the samples by a variable in the metadata.

- showSD:

  Show standard deviation from mean or not. (*default:* `TRUE`)

- log10_x:

  Log10-transform the x-axis or not. Often most variation is observed
  among the most abundant OTU's, log10-transforming the x-axis will
  highlight this better. (*default:* `TRUE`)

## Value

A ggplot2 object.

## Details

Currently only OTU level is supported.

## See also

[`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md)

## Author

Kasper Skytte Andersen <ksa@bio.aau.dk>

Mads Albertsen <MadsAlbertsen85@gmail.com>

## Examples

``` r
# Load example data
data("AalborgWWTPs")

# Rank abundance plot
amp_rankabundance(AalborgWWTPs, group_by = "Plant", showSD = TRUE, log10_x = TRUE)
```
