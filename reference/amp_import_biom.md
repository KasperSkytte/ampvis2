# (Defunct) Import OTU table from BIOM file

Since ampvis2 v2.7.6 `amp_import_biom()` has been implemented directly
in
[`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md)
instead. Don't use.

Reads a .biom file and converts it into an OTU table compatible with
ampvis2. This enables support for both the [QIIME](http://qiime.org/)
and [mothur](https://www.mothur.org/) bioinformatic pipelines, as both
software tools can output data in the [BIOM
format](http://biom-format.org/) (for mothur see
[make.biom](https://www.mothur.org/wiki/Make.biom)). Utilises the
[biomformat](https://github.com/joey711/biomformat) package, so both the
JSON and HDF5 versions of the BIOM format are supported.

## Usage

``` r
amp_import_biom(...)
```

## Arguments

- ...:

  Capture and ignore all args

## Value

A data frame

## See also

[`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md),
[`amp_import_usearch`](https://kasperskytte.github.io/ampvis2/reference/amp_import_usearch.md)

## Author

Kasper Skytte Andersen <ksa@bio.aau.dk>

## Examples

``` r
if (FALSE) { # \dontrun{
# First import the BIOM format OTU table:
biom_otutable <- amp_import_biom("path/to/file.biom")

# Then use amp_load() with or without metadata as normal:
d <- amp_load(biom_otutable, metadata)
} # }
```
