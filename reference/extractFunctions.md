# Extract functional information about Genera from the MiDAS field guide

Extract field related to properties and metabolism of all Genera from a
list obtained by
[`getMiDASFGData`](https://kasperskytte.github.io/ampvis2/reference/getMiDASFGData.md)
and return in a data frame.

## Usage

``` r
extractFunctions(FGList)
```

## Arguments

- FGList:

  Data list obtained by
  [`getMiDASFGData`](https://kasperskytte.github.io/ampvis2/reference/getMiDASFGData.md).

## Value

A data frame where each row is a Genus and each column is a "function".

## Author

Kasper Skytte Andersen <ksa@bio.aau.dk>
