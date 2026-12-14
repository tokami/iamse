# Reference points

`plot_iamse_refs()` shows the reference points estimated by
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
over the historical years, and the projection years with given
conditions
([`add_future()`](https://tokami.github.io/iamse/reference/add_future.md);
after the dashed line): one panel per reference level, a line for the
reference point of each year (they change with time-varying processes)
and, for stochastic reference points, a band for the 80% interval over
the replicates.

## Usage

``` r
plot_iamse_refs(
  dat,
  refs = c("Fmsy", "MSY", "Bmsy", "B0"),
  col = iamse_cols(1)
)
```

## Arguments

- dat:

  Data with reference points
  ([`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)).

- refs:

  Reference levels to plot. Default: `Fmsy`, `MSY`, `Bmsy` and `B0`, as
  far as estimated.

- col:

  Colour. Default the first colour of
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

## Value

Invisibly `NULL`. The graphical parameters are restored.

## See also

[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
[`plot_iamse_prod()`](https://tokami.github.io/iamse/reference/plot_iamse_prod.md)
