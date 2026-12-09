# Calculate Jensen-Shannon Divergence distances

Calculate Jensen-Shannon Divergence distances

## Usage

``` r
dist.JSD(abund, pseudocount = 0.000001)
```

## Arguments

- abund:

  Abundance table with samples as rows and OTUs as columns, i.e. the
  transposed `data$abund` of an `ampvis2` object. Distances are
  calculated between the rows.

- pseudocount:

  Pseudocount to use instead of 0-divisions. (*default:* `0.000001`)

## Value

A distance matrix of class `dist`.
