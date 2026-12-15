# Sample a composition

`sample_comp()` draws `n` fish from a composition (numbers at length or
age): multinomial, or Dirichlet-multinomial with precision `theta` (the
proportions are first drawn from a Dirichlet distribution with
parameters `theta * p`). See `set$sampling` in
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

## Usage

``` r
sample_comp(x, spec, seed)
```

## Arguments

- x:

  Expected composition (non-negative).

- spec:

  List with `n` (fish per sample) and `theta` (`Inf`: multinomial).

- seed:

  Seed of the sample.

## Value

The sampled numbers per class (sum `n`), or zeros if `x` is empty.
