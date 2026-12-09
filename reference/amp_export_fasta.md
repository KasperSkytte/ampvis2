# Export raw DNA sequences

Export sequences from an ampvis2 object with added taxonomy.

## Usage

``` r
amp_export_fasta(data, filename = "exported_sequences.fa", tax = TRUE, ...)
```

## Arguments

- data:

  (*required*) Data list as loaded with
  [`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md).

- filename:

  File name of the exported FASTA file. (*default:*
  `"exported_sequences.fa"`)

- tax:

  (*logical*) Add taxonomic strings to the output or not. (*default:*
  `TRUE`)

- ...:

  Additional arguments directly passed to
  [`write.dna`](https://rdrr.io/pkg/ape/man/write.dna.html).

## See also

[`amp_load`](https://kasperskytte.github.io/ampvis2/reference/amp_load.md),
[`amp_export_otutable`](https://kasperskytte.github.io/ampvis2/reference/amp_export_otutable.md)

## Author

Kasper Skytte Andersen <ksa@bio.aau.dk>

Mads Albertsen <MadsAlbertsen85@gmail.com>

## Examples

``` r
# Load example data
data("AalborgWWTPs")

# Export fasta sequences as "exported_sequences.fa"
if (FALSE) { # \dontrun{
amp_export_fasta(AalborgWWTPs)
} # }
```
