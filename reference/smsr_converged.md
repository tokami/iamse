# Did an smsR fit converge?

Did an smsR fit converge?

## Usage

``` r
smsr_converged(fit, pdHess = FALSE, gr.tol = 0.1)
```

## Arguments

- fit:

  smsR fit

- pdHess:

  logical; require a positive definite Hessian as well

- gr.tol:

  largest absolute gradient of the fixed effects that are not on one of
  smsR's bounds (smsR's criterion: 0.1)

## Value

Logical.
