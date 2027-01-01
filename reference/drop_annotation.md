# Drops a column from the variant table that the user no longer needs

Drops a column from the variant table that the user no longer needs

## Usage

``` r
drop_annotation(musica, column_name)
```

## Arguments

- musica:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  object.

- column_name:

  Name of column to drop

## Value

None

## Examples

``` r
data(musica)
drop_annotation(musica, "Variant_Type")
```
