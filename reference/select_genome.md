# Helper function to load common human or mouse genomes

Helper function to load common human or mouse genomes

## Usage

``` r
select_genome(x)
```

## Arguments

- x:

  Select the hg19 or hg38 human genome or the mm9 or mm10 mouse genome
  in UCSC format. Case doesn't matter, and `"19"`, `"GRCh37"`, `"38"`,
  `"GRCh38"`, `"GRCm38"` and `"MGSCv37"` are also accepted.

## Value

Returns BSgenome of given version

## See also

[`supported_genomes`](https://campbio.github.io/musicatk/reference/supported_genomes.md)
lists the builds.

## Examples

``` r
g <- select_genome(x = "hg38")
```
