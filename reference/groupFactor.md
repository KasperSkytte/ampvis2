# Combine one or more variables into a single grouping factor

Used internally to group samples by one or more metadata variables. The
order of the levels of factor variables is kept, so that the groups are
plotted in the same order as defined in the metadata. Character and
numeric variables are sorted as usual. When multiple variables are
combined, the levels are sorted by the first variable, then by the
second, and so on.

## Usage

``` r
groupFactor(metadata, group_by, sep = " ")
```

## Arguments

- metadata:

  A data frame or data.table with the variables.

- group_by:

  Character vector with one or more column names in `metadata`.

- sep:

  Separator used when combining multiple variables. (*default:* `" "`)

## Value

A factor with the same length as the number of rows in `metadata`.
Unused levels are dropped.

## Details

Replacement for ":::" to suppress R CMD CHECK warnings
