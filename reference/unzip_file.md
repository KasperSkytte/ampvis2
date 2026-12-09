# Unzip file

If the specified file has zip signature will unzip it to a tempfile and
return the path to the decompressed file. The extension is kept from the
file within the archive and only one file inside the archive is allowed.

## Usage

``` r
unzip_file(file)
```

## Arguments

- file:

  data (*required*) Data list as loaded with
  [`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md).

## Value

Path to the decompressed file. If not a zip file, returns `file` without
doing anything.
