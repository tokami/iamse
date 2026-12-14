# Finish an HCR created by a def_hcr\_\*() function

Forces the arguments the rule was defined with (so that it does not
depend on objects that change later), drops the settings list from the
rule's environment (it can be large, e.g. with `set$errs`), and, for
scripts written for earlier versions, assigns the rule to `env`.

## Usage

``` r
new_hcr(fun, id, type = "tac", env = NULL, drop = c("set.", "template"))
```

## Arguments

- fun:

  the rule function

- id:

  identifier

- type:

  "tac", "f" or "escapement"

- env:

  `NULL` or an environment to assign the rule to

- drop:

  names of objects to remove from the rule's environments

## Value

the HCR
