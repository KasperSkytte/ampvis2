# (Defunct) Import OTU table from USEARCH pipelines

Since ampvis2 v2.7.6 `amp_import_usearch()` has been implemented
directly in
[`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md)
instead. Don't use.

Reads an OTU count table and a corresponding sintax taxonomy table from
a [USEARCH](http://www.drive5.com/usearch/) analysis
[pipeline](http://www.drive5.com/usearch/manual/ex_miseq.md), and then
converts and combines them into an OTU table compatible with ampvis2.

## Usage

``` r
amp_import_usearch(...)
```

## Arguments

- ...:

  Capture and ignore all args

## Value

A data frame

## Author

Kasper Skytte Andersen <ksa@bio.aau.dk>

## Examples

``` r
if (FALSE) { # \dontrun{
# First import the usearch format OTU table:
usearch_otutable <- amp_import_usearch(
  otutab = "/path/to/otutab.txt",
  sintax = "/path/to/sintax.txt"
)

# Then use amp_load() with or without metadata as normal:
d <- amp_load(usearch_otutable, metadata)
} # }
```
