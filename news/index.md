# Changelog

## iamse 0.2.5 (development version)

### Bug fixes

- Implementation noise (`set$noise$time$Imp`, `set$noise$rep$Imp`) also
  applies to rules that advise a fishing mortality (`type = "f"`, e.g.
  [`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md)).
  Before, only TACs and escapement biomasses had it, so that comparisons
  favoured the F rules. This changes the results of these rules in runs
  with implementation noise.

- The conversion of a TAC or escapement biomass to F uses the `recBeta`
  of the year with its noise, as the operating model does. Before, it
  used `dat$recBeta` without noise, and the first year’s value if it
  varied over the years. This matters for `"ricker"` and
  `"bent-hyperbola"` with spawning later in the advice period.

- `dat$SR = "bevholt2"` (`R = S / (recAlpha + recBeta * S)`) works
  everywhere:
  [`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md) did
  not know it (no recruitment, so wrong reference points), and the
  conversion of a TAC to F ignored `recAlpha`.

- The reference points include noise on the stock-recruitment parameters
  (`set$noise$...$Alpha`, `$Beta`), as the history and the projection
  do. This changes them for `"ricker"`, `"bevholt2"` and
  `"bent-hyperbola"` in runs with such noise.

- An unknown `dat$SR` is an error.

- When the conditioning on an assessment fails because the stock cannot
  sustain the assessment’s F (F above Fcrash), the error says so and in
  how many years, instead of only that the replicates did not converge.

### New features

- `condition_on_sam(survival = TRUE)` applies the process error on
  survival that SAM estimated for each year and age to the numbers at
  age of the history, and returns the noise that continues it in the
  projection (`noiseN`, for `set$noise$time$N`).
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  returns it as `logNdev`.

- Process noise on the numbers at age, as the process error on survival
  of SAM: `set$noise$time$N`, `c(sd, rho, bias.cor)` or a
  `list(sd, rho, bias.cor, cor)` with one `sd` per age (see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)).
  It multiplies the numbers at the start of each year, in the history,
  the projection, the stochastic reference points and the conditioning.
  Default: none, and the results of such runs do not change.

- `dat$Fseason`: the seasonal pattern of fishing mortality in the
  projection (one value per calendar season, normalised to a mean of 1;
  default all 1, as before). A TAC is converted to F with this pattern
  ([`get_f()`](https://tokami.github.io/iamse/reference/get_f.md),
  [`pred_catch()`](https://tokami.github.io/iamse/reference/pred_catch.md)
  with `fseason`), F and escapement rules keep their annual F as the sum
  over the seasons, and the seasons before the next advice continue in
  the pattern. The reference points
  ([`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md),
  [`sbr()`](https://tokami.github.io/iamse/reference/sbr.md),
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
  [`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md))
  use the same pattern; the historical F is `dat$FM` as given.

- A trawl survey as observation model of the survey compositions at
  length: `set$sampling$IL` with `type = "survey"` simulates the hauls
  of a survey from the expected numbers at length
  ([`sample_survey()`](https://tokami.github.io/iamse/reference/sample_survey.md)):
  a gear selectivity at length with an optional dome, a log-normal year
  effect of catchability, patchy hauls (log-normal density, hauls
  outside the distribution), size segregation between hauls, Poisson
  catches, and the subsampling of the small fish with raising to the
  haul’s catch. `obsIL` is then the raised mean catch per haul at length
  and `obs$obsILn` the number of fish measured. `set$sampling$IL` and
  `$IA` may give one specification per survey.

- Ageing error: `set$ageError` (the sd of a normal reading error in
  years, or a matrix of read ages given true ages) applies to the age
  compositions `obsCA`, `obsCAS` and `obsIA` before they are sampled.

- `dat$gtgNodes = "smooth"`: as `"slice"`, but the numbers at Linf are
  interpolated between the growth-type groups (each group is spread over
  its neighbours’ slices by a hat function of the probability) instead
  of a step at the slice bounds, so that the compositions at length are
  not lumpy where survival differs between neighbouring groups. Equal
  numbers in the groups still give exactly the normal distribution.

- `dat$spawnSD` spreads the birth date within a cohort (sd in years,
  default 0): the length distribution of each age-season group is the
  mixture over the birth dates
  ([`len_dist()`](https://tokami.github.io/iamse/reference/len_dist.md),
  Gauss-Hermite quadrature), which widens the young fish by about their
  growth rate times `spawnSD`. Every process averaged over length
  (weight, maturity, selectivity, Gislason M) and the compositions at
  length use it.

- smsR connector (the seasonal stock assessment model SMS, package
  `smsR`, <https://github.com/nissandjac/smsR>, in Suggests):
  [`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
  fits smsR to the catch and survey indices at age and advises the catch
  of a short-term forecast at status quo F, a target F (`rule = "f"`) or
  a target spawning stock biomass (`rule = "escape"`);
  [`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md)
  and
  [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md)
  condition the operating model on an smsR fit like
  [`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md).
  Both conditioning functions share
  [`cond_age()`](https://tokami.github.io/iamse/reference/cond_age.md);
  their results have the class `iamse.cond.age`, and `sam_sel()` is now
  [`faa_sel()`](https://tokami.github.io/iamse/reference/faa_sel.md).

- Seasonal catch at age: with catches observed per season
  (`dat$catchSeasons == dat$ns`, `ns > 1`),
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  and
  [`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
  return `obs$obsCAS`, a list of one years x ages matrix per season, and
  the weights, maturity and natural mortality at age per season
  (`WAAsS`, `WAAcS`, `propMatureS`, `obsMAAS`). Each season has
  catch-at-age noise of its own (`errs$time$eCmvAS`,
  [`caas_errs()`](https://tokami.github.io/iamse/reference/caas_errs.md)),
  drawn after all other noise, and `obs$obsCA` is the sum of the
  seasons. This changes `obsCA` (and so SAM rules) of runs with seasonal
  catches; runs without them do not change. `set$sampling$CA` samples
  `n` fish per season.

- [`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
  fits the seasonal smsR model when the operating model observes the
  catch per season (`seasonal = FALSE`: annual), with the recruitment
  season from `dat$spawning` and the season of each survey from its
  time. A fit counts as converged when
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) converged and the
  gradient of the parameters off smsR’s bounds is below 0.1
  (`pdHess = TRUE` also requires a positive definite Hessian).

### Breaking changes

- `stocklist` is rebuilt (`data-raw/stocklist.R`): European anchovy
  (`anchovy`), Atlantic cod (`cod`) and orange roughy (`roughy`) from
  FishBase with
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
  (orange roughy with the growth, length-weight relationship, natural
  mortality and steepness of the New Zealand assessment), and the
  generic short-, medium- and long-lived stocks of Wiedenmann et
  al. (2017) (`short`, `medium`, `long`). The former `flh`, `mlh`
  (pollack) and `slh` are gone; examples and vignettes use
  `stocklist$cod`.

- [`get_leslie_r()`](https://tokami.github.io/iamse/reference/get_leslie_r.md)
  solves the Euler-Lotka equation with the slope of the
  stock-recruitment function at the origin, the spawning output of
  [`get_ssb0()`](https://tokami.github.io/iamse/reference/get_ssb0.md)
  (fecundity, `pzbm`) and the plus group. It used to evaluate the
  stock-recruitment function at a spawning output of 1, ignore fecundity
  and have no plus group, so its `r` and generation time change.

- The survey biomass index uses the stock weight when the survey has a
  selectivity of its own (`dat$selI` differs from the fishery’s); with
  the fishery’s selectivity (the default) it still uses the catch
  weight.

- spict is a suggested package: only the SPiCT rules,
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
  and
  [`get_spict_targets()`](https://tokami.github.io/iamse/reference/get_spict_targets.md)
  need it.
  [`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
  and
  [`def_hcr_index()`](https://tokami.github.io/iamse/reference/def_hcr_index.md)
  no longer do.

- [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
  is rewritten. A metric is a quantity with an optional period,
  `<quantity>_<period>`: the quantities `catch`, `relcatch`, `cmsy`,
  `aavc`, `aavb`, `risk`, `risk2`, `risk3` (ICES risk types 1-3),
  `riskssb`, `bbmsy`, `ffmsy`, `trecov`, `t2risk`, `conv` over `all`
  (default), `firstN`, `lastN`, `yN`, `amax`, `st` or `lt` projection
  years, e.g. `"catch_first5"`, `"risk3_last10"`. The former names
  (`avRelCatch`, `PBBlim`, `CMSY`, `AAVCnew`, …) are dropped with a
  message. The rules `"noF"` and `"refFmsy"` are no longer special: a
  rule without catch has a catch of 0, and `relcatch` is relative to
  `ref.hcr` (default `"refFmsy"`). Reference points are taken by year,
  from the replicate’s own `refs` where stored. New arguments `level`,
  `interval = "range"` (the spread over the replicates instead of the
  confidence interval), `ref.hcr`, `risk.limit`; new methods
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
  Missing reference points (e.g. `Blim`) are an error that names them.

- [`est_cons_mets()`](https://tokami.github.io/iamse/reference/est_cons_mets.md)
  samples the same replicates for all rules and passes further arguments
  to
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md).

- `set$burnin` defaults to `NA`: no burn-in when the stock starts at its
  exact equilibrium for the initial F (all stock-recruitment functions
  with a closed-form equilibrium), 500 years otherwise (hockey-stick,
  bent hyperbola). The results are the same, the history is faster.
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)/[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
  follow the same rule.

- [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
  takes the maximum age (and so M) from the observed longevity in the
  wild first, then the growth studies, then the modelled estimate of
  FishBase (sprat: 6 instead of 21 years), and reports sources that
  differ by a factor of 2 or more.

- Growth-type groups (`dat$ngtg`, Hordyk et al. 2016): the recruits are
  split into equally likely groups that differ in Linf, and every
  process at length (weight, maturity, selectivity, fecundity,
  Gislason M) is evaluated at the group’s own length at age, for life.
  Length-selective fishing then removes the fast growers (Lee’s
  phenomenon), the catch length composition comes from the groups’ own
  lengths, and the reference points include the effect. All vectors at
  age are stacked over the groups; `ngtg = 1` (default) is the model as
  before. Implemented in all four engines
  ([`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)/[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md),
  [`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md),
  [`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md),
  the equilibria).

- `set$sampling` samples `n` fish per year from the catch and survey
  compositions at length and age (multinomial or Dirichlet-multinomial),
  with the same samples for all rules of a replicate.

- Survey compositions at age and length are recorded in the projection
  for every survey (before, only at age and only for surveys after the
  assessment). `obsCL` has the length-class midpoints as column names,
  as `obsIL`.

- The vignettes “Intra-annual dynamics”, “Time-varying processes”,
  “Harvest control rules” and “Conditioning on an assessment” are now
  articles of the website (same URLs), not installed with the package:
  they took over 5 minutes of `R CMD check` and two need packages that
  are not on CRAN (spict, stockassessment). The installed vignettes are
  “Getting started”, “MSE with iamse” and “The stock object”.

- New article “Length data: iamse and an individual-based model”
  (`vignettes/articles/length-data.Rmd`), with the IBM results of
  fishdynr precomputed by `data-raw/ibm_lfd.R`.

- [`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md)
  plots `c("catch", "risk")` by default and labels the axes with the
  metric’s description.

- All functions are renamed to snake_case, e.g. check_dat(), run_mse(),
  init_pop(), advance_pop(), sim_pop(), plot_iamse_cw(); there are no
  aliases for the old names. Arguments and the elements of dat and set
  keep their names. The deprecated est.ref.levels.stochastic() and
  est.productivity.stochastic() are removed (use est_ref_levels() and
  est_productivity()). Old -\> new: add.future() -\> add_future(),
  advancepop() -\> advance_pop(), check.dat() -\> check_dat(),
  check.set() -\> check_set(), check.spict.dat() -\> check_spict_dat(),
  combine.resMSE() -\> combine_res_mse(), condition.on.spict() -\>
  condition_on_spict(), def.hcr.conscat() -\> def_hcr_conscat(),
  def.hcr.escape() -\> def_hcr_escape(), def.hcr.index() -\>
  def_hcr_index(), def.hcr.pseudo() -\> def_hcr_pseudo(), def.hcr.ref()
  -\> def_hcr_ref(), def.hcr.sam() -\> def_hcr_sam(), def.hcr.spict()
  -\> def_hcr_spict(), def.hcr.spict.ices() -\> def_hcr_spict_ices(),
  est.cons.mets() -\> est_cons_mets(), est.depletion() -\>
  est_depletion(), est.metrics() -\> est_metrics(), est.productivity()
  -\> est_productivity(), est.ref.levels() -\> est_ref_levels(),
  est.tac() -\> est_tac(), fpat() -\> f_pat(), gen.noise() -\>
  gen_noise(), get.converged() -\> get_converged(), get.errs() -\>
  get_errs(), get.f() -\> get_f(), get.leslie.r() -\> get_leslie_r(),
  get.spict.targets() -\> get_spict_targets(), get.ssb0() -\>
  get_ssb0(), gettacs() -\> get_tacs(), hcr.ids() -\> hcr_ids(),
  iamse.col() -\> iamse_col(), iamse.cols() -\> iamse_cols(),
  iamse.par() -\> iamse_par(), initdistR() -\> init_dist_r(), initpop()
  -\> init_pop(), is.hcr() -\> is_hcr(), muconv() -\> mu_conv(),
  plotiamse() -\> plot_iamse(), plotiamse.b() -\> plot_iamse_b(),
  plotiamse.boxplot() -\> plot_iamse_boxplot(), plotiamse.conditioning()
  -\> plot_iamse_conditioning(), plotiamse.cw() -\> plot_iamse_cw(),
  plotiamse.f() -\> plot_iamse_f(), plotiamse.kobe() -\>
  plot_iamse_kobe(), plotiamse.lh() -\> plot_iamse_lh(),
  plotiamse.prod() -\> plot_iamse_prod(), plotiamse.quant() -\>
  plot_iamse_quant(), plotiamse.refs() -\> plot_iamse_refs(),
  plotiamse.tradeoff() -\> plot_iamse_tradeoff(), plotiamse.ts() -\>
  plot_iamse_ts(), recfunc() -\> rec_func(), run.mse() -\> run_mse(),
  sdconv() -\> sd_conv(), simpop() -\> sim_pop(), spict.reportmode1.ok()
  -\> spict_reportmode1_ok(), thin.resMSE() -\> thin_res_mse().

- HCRs are now objects. def.hcr.\*() return a rule of class “hcr” (a
  function with attributes id and type) instead of assigning a function
  to the global environment and returning its name. set\$hcr is a list
  of rules:

  ``` R
  set$hcr <- list(def.hcr.ref(set. = set), def.hcr.index(id = "r23"))
  ```

  Custom rules are made with the new hcr(fun, id, type), see
  vignette(“hcrs”). A character vector of names in set\\hcr still works
  (the functions are looked up in the global environment) but gives a
  deprecation message; the argument env of def.hcr.\*() is deprecated.
  The rules carry their settings with them, also to parallel workers,
  and no longer the whole settings list (set\\errs).

- A rule gives its advice either as a catch (type = “tac”) or as an
  annual fishing mortality (type = “f”, e.g. def.hcr.ref()); the
  operating model dispatches on the type instead of on the id prefixes
  noF/refFmsy/consF, so custom F-based rules are possible and any id may
  be used. For rules of type “f” the realised catch is recorded as TAC1
  (consF\_\* recorded NA).

- Changes results: a single value of dat\\M is now the average natural
  mortality of the adults (maturity-weighted mean over the age-season
  groups). check.dat() scales dat\\Msel (by default Gislason’s
  size-dependent

  13. to an adult mean of 1; before, it was scaled to a maximum of 1 at
      the smallest fish, so a given M applied to age 0 and adults had a
      much lower M (pollack, stocklist\\mlh: adult M of 0.013-0.03 for M
      = 0.282, Fmsy 0.03; now Fmsy 0.33). A user matrix dat\\Msel is
      rescaled the same way. Without dat\\M, the unscaled Gislason M is
      used as before (dat\\M is now its adult average instead of its
      maximum; the dynamics are unchanged).

- est.ref.levels() and est.ref.levels.stochastic() are now one function,
  est.ref.levels(dat, set, stochastic = TRUE, …), and likewise
  est.productivity(). The stochastic version is the default; it uses the
  noise in set and falls back to one deterministic replicate when there
  is no noise (the default of check.set()), so the default works for
  both. stochastic = FALSE switches the noise off.
  est.ref.levels.stochastic() and est.productivity.stochastic() still
  work, with a deprecation message.

- Changes results: dat\\ref now has one row per historical year. With
  time-varying natural mortality, Msel, selectivity, weight at age,
  steepness or R0, the reference points are estimated for each distinct
  combination of them over the years (timevarying = TRUE, default)
  instead of for the average conditions (timevarying = FALSE). run.mse()
  and est.metrics() use the reference points of the last historical year
  in the projection. dat\\refdist holds the replicates of the stochastic
  estimation and dat\$refyear the combination of each year.

- est.productivity() returns an object of class “iamse.prod”; blims is a
  list (one element per combination), the default nf is 100, and the
  production is the mean over the last set\$refYearsMSY years.

- The plotting functions have a new look and palette (see below).
  plotiamse.cw(), plotiamse.b() and plotiamse.f() call plotiamse.ts();
  the trend line is no longer drawn by default (trendline = FALSE), the
  legend sits top left, and the x axis is labelled “Year”.

### New features

- `dat$MLinf` chooses the Linf of the Gislason natural mortality with
  growth-type groups: `"group"` (default, as before), each group’s own
  Linf, which makes M almost a function of age; `"population"`, the
  stock’s Linf, so M depends only on length and the fast growers of a
  cohort die more slowly. Low F estimated by length-based methods is
  sensitive to the difference (`dev/survey_lbi/`).

- `dat$Mstep = "mean"` averages the Gislason natural mortality of a time
  step along the growth within the step, instead of taking it at the
  mid-step length (`"mid"`, default, as before). The survival of small
  fish, whose M changes fast with length, then no longer depends on the
  length of the time step.

- `dat$gtgNodes = "slice"` places each growth-type group at the
  conditional mean of its equal-probability slice of Linf and adds the
  spread within the slice to its CV of length
  (`gtg_groups(nodes = "slice")`), so the mixture keeps the population’s
  CV of Linf in its tails. `"midpoint"` (default) is the old behaviour.

- [`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
  conditions the operating model on a fitted SAM assessment (package
  stockassessment): the historic fishing mortality is fitted to SAM’s
  spawning stock biomass, the selectivity of each year is taken from
  SAM’s F at age (`sel`), the recruitment deviations are fitted to SAM’s
  recruitment (`rec`), and `R0` is scaled to SAM’s level (`rescale.R0`).
  It shares the fitting core with
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
  (whose results are unchanged);
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  extracts the targets, and
  [`plot_iamse_conditioning()`](https://tokami.github.io/iamse/reference/plot_iamse_conditioning.md)
  and [`print()`](https://rdrr.io/r/base/print.html) show the fit.

- fishbase_stock() parameterises a stock from FishBase with the package
  rfishbase (suggested, not required): growth, length-weight
  relationship, maturity, maximum age, natural mortality (Then et
  al. 2015) and, with several seasons, the spawning season. Missing
  values come from empirical relationships; selectivity is assumed equal
  to maturity unless given. The result has an attribute “sources” with
  the source of every value and is passed to check_dat().

- add.future() sets the conditions of the operating model for the
  projection years: natural mortality (M or a factor Mfac), its age
  pattern, selectivity, weight at age (or a factor Wfac), steepness and
  R0. Before, the projection always kept the conditions of the last
  historical year. est.ref.levels() estimates the reference points of
  the future conditions as well, and dat\$ref gets a row for each of
  those years; run.mse(), the rules that use the true reference points
  (def.hcr.ref(), def.hcr.escape()) and est.metrics() follow them.
  plotiamse.refs() marks the start of the projection. See
  vignette(“timevarying”).

- check.dat() accepts per-year inputs (M, Msel, sel lists) that reach
  beyond dat\$ny. Averaged and final reference points (timevarying =
  FALSE, get.final = TRUE) use the historical years only.

- def.hcr.escape(): escapement rules, which leave a target total biomass
  (Blim, Bmsy, times frac, or an absolute value) at the end of the
  advice period and catch the rest, optionally with a cap on F (Fcap).
  They are rules of the new type “escapement” (hcr(type =
  “escapement”)): the advice is a biomass (column B1, … of the advice,
  new argument B. of gettacs()), the operating model finds the F that
  leaves it (none if the stock is below it; get.f() gained what =
  “TSB”), and records the realised catch as TAC. Ported from the
  escapement branch. pars of the rules now include blim.

- Fecundity: dat\$fecun (relative fecundity per unit of mature biomass,
  a single value, one per age or one per age-season group) now enters
  the spawning output that drives recruitment, consistently in
  initpop(), advancepop(), simpop() (reference points), sim.hist()
  (conditioning) and the unfished spawning output per recruit. Before,
  check.dat() set it but only sbr() used it. A constant fecundity
  changes nothing with Beverton-Holt recruitment and steepness; a
  pattern over ages does. The reported SSB stays spawning biomass.

- A palette derived from the colours of the logo, iamse.cols(), checked
  for colour-vision deficiencies (deuteranopia, protanopia, tritanopia)
  and normal vision, with the ink colours iamse.col() and the graphical
  parameters iamse.par(). The colour of a rule follows its name, so it
  stays the same when only some rules are shown (argument hcrs).

- New plots:

  - plotiamse.ts(): any quantity over time (F, catch, TSB, SSB, ESB,
    TAC, recruitment), absolute or relative to the reference points,
    with the history shaded, median and interval bands per rule,
    reference lines that follow time-varying reference points, single
    replicates (reps) and labels at the line ends;
  - plotiamse(): F, catch and biomass stacked with one x axis;
  - plotiamse.kobe(): stock status plot (B/Bmsy vs F/Fmsy);
  - plotiamse.boxplot(): distribution over replicates of a quantity in
    the projection, per rule;
  - plotiamse.refs(): reference points over the years;
  - plotiamse.lh(): natural mortality, selectivity, maturity and weight
    at age, per period of time-varying processes. plotiamse.tradeoff()
    labels the points directly and marks the risk limit;
    plotiamse.prod() shows the interval and the MSY and Blim points of
    each production curve. plotiamse.conditioning() shows the operating
    model as median and range of the replicates (single lines with reps
    = TRUE), the 95% confidence interval of the assessment’s B/Bmsy, and
    one legend; get.spict.targets() returns that interval as bbmsy.ci.

- New vignette(“timevarying”) on time-varying processes.

- check.dat() accepts dat\$FM as a vector of annual F (spread evenly
  over the seasons).

- hcr(), is.hcr(), hcr.ids() and a print method for rules.

- gettacs() gained the argument F. for rules that advise a fishing
  mortality.

- est.ref.levels() and est.ref.levels.stochastic() raise the upper bound
  of the Fmsy search (four-fold at a time, up to the new argument
  fmax.limit = 100) while Fmsy is found at the bound, and warn when it
  is still there. The default grid of est.ref.levels() is now seq(0, 10,
  0.1) (was seq(0, 5, 0.1)), the default fmax of est.depletion() 100
  (was 10).

- def.hcr.spict.ices() gained a `reportmode` argument, defaulting to
  automatic detection via the new spict.reportmode1.ok(). The released
  spict cannot run spict::add.man.scenario() on a reportmode 1 fit,
  while the iamse branch of spict can; reportmode 1 is ~1.8x faster for
  identical advice. Previously the mode was hard-coded, which meant
  either an unnecessary slowdown or a silent fallback to constant catch
  in every advice year, depending on which spict was installed.

- gettacs() is exported and documented, for custom HCRs.

- def.hcr.index() has been documented anew (the previous documentation
  described a different function signature, vectorised arguments and a
  clType = “F” that do not exist) and rejects assessmentInterval != 1,
  which it does not support.

- check.set() documents set\\assessmentTiming and
  set\\assessmentInterval.

- Three new vignettes: “Intra-annual dynamics” (seasons), “Harvest
  control rules” (hcrs) and “Conditioning on a SPiCT assessment”
  (conditioning).

- thin.resMSE(): drops the per-replicate observations, deviations and
  reference table from a run.mse() result. They are ~95% of the object
  and are not read by est.metrics(), summary(), get.converged() or the
  plotiamse.\* functions. A 50-replicate, 18-HCR, 96-year chunk goes
  from ~770 MB to ~45 MB in memory, which is the difference between an
  analysis of several such chunks fitting in memory and being killed by
  the OS.

- def.hcr.spict.ices(): SPiCT harvest control rule following the ICES
  technical guidelines (May 2025). Derives the advice with
  spict::add.man.scenario(), sets it to zero when the biomass at the
  start of the management period is more likely than not below blim \*
  Bmsy, and splits a multi-annual management period into one TAC per
  year.

- combine.resMSE(): merges run.mse() results from several chunks
  (e.g. one job per seed) into a single object.

- plotiamse.cw(), plotiamse.b() and plotiamse.f() gained labs, cols,
  yaxt, xaxt, lty.trend, leg.pos, leg.ncol, leg.cex and leg.bg.

- plotiamse.tradeoff() gained labs, cols, pchs, alpha, uncert.type,
  cross.hcrs, connect, cols.connect, shade, xlab, ylab, yaxt, xaxt,
  leg.pos, leg.ncol and leg.cex. Uncertainty is now drawn as a filled
  box by default (uncert.type = “cross” restores the previous crossing
  segments), a single element of xlim/ylim may be NA to fix only one end
  of an axis, and automatic limits ignore non-finite confidence
  intervals instead of failing.

### Bug fixes

- The Gislason M is averaged over the continuous length distribution of
  each age-season group (by quadrature, constant below 10 cm), not over
  the length classes. A young group’s lengths span less than one class,
  so neighbouring growth-type groups got the same M at the class
  midpoints: their survival had plateaus and steps, and the compositions
  at length were lumpy. M at age changes by up to 6% for the young fish
  (cod).

- `dat$FM` and `dat$M` are by calendar season. The age-season groups
  count the seasons since birth, and they used to take the F and M of
  the column of their season since birth, so with spawning in another
  season than the first F and M were shifted in time (spawning in Q3:
  the F of column 1 acted in Q3). Each group now takes the calendar
  season it is in (`dat$as2c`, from the main spawning season) in
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md),
  [`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md),
  [`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md),
  [`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md),
  [`sbr()`](https://tokami.github.io/iamse/reference/sbr.md) and
  [`get_leslie_r()`](https://tokami.github.io/iamse/reference/get_leslie_r.md).
  Nothing changes with spawning in season 1 or with the same F and M in
  all seasons. With spawning in several seasons, the cohorts of the
  other seasons get the F and M of the main one’s calendar (an
  approximation, as before).

- The survey compositions at length (`obsIL`) use the lengths at the
  survey date (`dat$plbaI`), not at the middle of the time step. With
  one season per year a survey in February used to see the lengths of
  July.

- With `dat$gtgNodes = "slice"` each growth-type group has the exact
  length distribution of its slice of Linf
  ([`len_dist()`](https://tokami.github.io/iamse/reference/len_dist.md)),
  so the groups together are exactly normal. The normal with the slice’s
  variance used before had too thin tails beyond about 2.5 sd: the far
  tail of an abundant 0-group was less than half of the normal’s
  (`dev/survey_lbi/zero_group.R`).

- With several seasons (`dat$ns > 1`), the survey observations (`obsI`,
  `obsIA`, `obsIL`) applied only `1 / ns` of the mortality between the
  start of the season and the survey: the time since the start of the
  season (in years) multiplied the mortality *per season*. A survey in
  the middle of a quarter saw the fish after an eighth of the quarter’s
  Z instead of half. The young fish (high M) were over-represented in
  the survey, about two-fold for cod at 20 cm. With one season per year
  nothing changes.

- [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
  and
  [`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md)
  with `ncores > 1` failed on Windows, where
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  cannot fork; they now run serially there, as documented.

- [`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md)
  read memory before the start of the surplus production when
  `set$refYearsMSY` was not below `set$refYears` (possible when
  `refYears` is changed after
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)):
  the yield, and so the reference points of
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
  differed between identical calls and could be `NaN`. The window is now
  at most `set$refYears - 1` years, in C++ and in R.

- Rules printed with the
  [`print.hcr()`](https://tokami.github.io/iamse/reference/hcr.md)
  method of stockassessment (SAM) once that package was loaded, and
  failed. Rules now have the class `c("iamse.hcr", "hcr")`, with their
  own print method.

- `check_dat(NULL)`, documented as a generic stock, had no length,
  weight, maturity or natural mortality, and
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  with only some of `Linf`, `K`, `t0` failed in the natural mortality.
  Without growth parameters and without `weight` at age, growth now
  defaults to `Linf = 100`, `K = 0.1`, `t0 = -0.1`, and with growth the
  length-weight relationship to `lwa = 0.01`, `lwb = 3`.

- [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  left maturity and selectivity undefined (`NA`) for a stock with growth
  but without `Lm50`, `Lm95` or `mat`, and the reference points were
  `NaN`. Maturity now defaults as in
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md):
  `Lm50` from `Linf` (Froese and Binohlan 2000) and `Lm95 = 1.1 Lm50`,
  also when only `Lm50` is given (which used to be an error); the
  fishery selectivity follows maturity as before. Given `Lm95` without
  `Lm50` reports the missing `Lm50` (the message named the wrong
  parameter).

- **All stochastic results change.** The fixes below change the noise of
  every replicate; results with noise differ from earlier versions.

- All rules of a replicate now see the same projection noise (common
  random numbers): run.mse() draws the noise of the projection once per
  replicate (draw.proj.errs()) and gives it to every rule. Before, each
  rule drew it year by year from the random number stream after the
  previous rule, so differences between rules included different
  recruitment and observation noise.

- Between-replicate noise (set\\noise\\rep, e.g. of R0, M, h) was drawn
  anew in every projection year; it now keeps the value of the
  replicate’s history.

- Autocorrelated noise with bias correction (rho \> 0, third element 1
  or 2) had a mean below 1 (0.956 for sd 0.5, rho 0.3; 0.88 for rho
  0.6): the AR(1) recursion ran on draws that already included the
  log-scale mean. gen.noise() now runs it on the deviations and adds the
  mean once, and an autocorrelated series starts in its stationary
  distribution instead of at exactly 1.

- Surveys in the projection: advancepop() mapped every survey to season
  1 (with ns \> 1 a survey later in the year was projected from the
  start of the year with the mortality of season 1; the index jumped by
  7% at the start of the projection for the default surveys and ns = 4),
  and ignored set\$surveyBeforeRec. Both now as in initpop().

- run.mse() with fest and set\$errs (e.g. after condition.on.spict())
  reused the historical noise in the projection years.

- The noise of the age- and length-structured observations (obsCA,
  obsCL, obsIA) in the projection was taken from the historical years.

- With spawning in several seasons, the unfished spawning output per
  recruit of a later spawning season left out the recruits of the
  earlier spawning seasons of the same year (get.ssb0(), simpop()), so
  an unfished stock settled slightly above R0 (about 1e-6 relative for
  stocklist\$mlh; more for stocks that mature within their first year).
  It now follows the season loop of the operating model and recruits
  exactly R0 in every spawning season.

- Changes results with pzbm \> 0: the unfished spawning output per
  recruit that anchors steepness (get.ssb0(), simpop()) was not
  discounted by the mortality before spawning, exp(-pzbm \* Z), while
  the spawning output fed to the stock-recruitment function was. An
  unfished stock therefore recruited below R0 (1% at pzbm = 0.3 for
  stocklist\$mlh) and the effective steepness was off. get.ssb0() gained
  the argument pzbm; get.leslie.r() discounts too. Results with pzbm = 0
  (the default) do not change.

- sbr() did not work with a dat from check.dat(): it read dat\\weightFs,
  which is never created, treated dat\\M as a vector by age, and was
  annual without a plus group. It now takes a dat from check.dat() and
  computes the equilibrium spawning output or yield per recruit of the
  operating model itself (seasons, plus group, spawning maturity matw,
  fecundity, pzbm, catch weight), for a vector of F and, with the new
  argument `year`, for the conditions of a given year. It agrees with
  simpop() at equilibrium.

- Stocks given at age without growth parameters failed or were wrong for
  ns \> 1: a maturity matrix stopped initpop()
  ([`by()`](https://rdrr.io/r/base/by.html) on a matrix), Msel was not
  wrapped in a list, weight\[, 1\] took the first season instead of the
  first year, a scalar M was not expanded to a years x seasons matrix,
  and simpop() (C++) read age x season matrices season by season while
  the R code read them age by age. check.dat() now stores mat, weight,
  weightF and the elements of sel, Msel and selI as vectors in
  age-season order (also accepted: an age x season matrix or one value
  per age). Without Msel, M is the same at all ages; a given Msel is
  scaled to an adult mean of 1 also without growth parameters. A stock
  given at age now gives the same results as the same stock given at
  length. add.future() converts age x season matrices too.

- Changes results: processes derived from length are now averaged over
  the lengths within an age-season group, including products of
  processes. dat\\weight is the mean weight of a group instead of the
  weight at its mean length (about 3% higher at CVlen = 0.1, 7% at
  0.15); dat\\weightF is the mean weight of the caught fish, which are
  larger than the average fish of a partly selected age (up to 30-75%
  heavier); and the spawning biomass uses the new biomass-weighted
  maturity dat\\matw (mature fish are the heavier ones), while dat\\mat
  stays the proportion mature. For stocklist\$mlh, MSY increases by 8%
  and Fmsy by 7% at CVlen = 0.1 (18% and 14% at CVlen = 0.15). Only
  stocks whose processes are derived from length parameters are
  affected.

- A TAC was converted to F with the stock weight but taken with the
  catch weight; with lwaF/lwbF different from lwa/lwb the realised catch
  differed from the TAC. get.f() and predCatch() gained the argument
  weightF.

- The length classes ended at 1.2 \* Linf, which truncated the length
  distribution of the old fish (about 9% at CVlen = 0.15) and biased the
  averages over length. They now extend to Linf \* max(1.2, 1 + 4 \*
  CVlen).

- check.dat() failed when the selectivity was given as a matrix at age
  (`dim(dat$sel) == c(amax, ns)` inside `&&`, an error since R 4.3).

- The deviations of the stock-recruitment shape parameters (recAlpha,
  recBeta) in the historical period used the year-1 deviation in every
  year (initpop(), prep.hist()); they now follow the year, as in the
  projection. This only affects relationships that use recAlpha/recBeta
  (e.g. Ricker, bevholt2) when their noise is switched on.

- condition.on.spict() skipped seeding when set\\seed was NA (the
  default of check.set()). It now seeds like run.mse(): without
  set\\seed a seed is drawn from the random number stream, and it is
  returned as `seed`.

- The length-based check.dat() rejected an M matrix with fewer rows than
  dat\$ny; like the age-based branch, it now repeats the last year. The
  age-based branch’s message about this now respects verbose.

- Observation periods (dat\\nyC, dat\\nyI, dat\\nyE) longer than dat\\ny
  were shortened silently (only a message with verbose = TRUE, and never
  in parallel runs); check.dat() now gives a warning.

- check.set() no longer resets the index noise (set\\noise\\time\\I,
  set\\noise\\rep\\I) to zero when it is given before calling
  check.set(); it tested the setting set\\noiseI of earlier versions. A
  noise vector that is not of length 3 is now replaced by c(0, 0, 0), as
  the message says, and set\\refMethod is checked to be “mean” or
  “median” (it was reset to “mean” when set\$refYears \< 100).

- est.ref.levels() and est.productivity() gave NaN reference points when
  set\$errs held the errors of the historical period (e.g. a settings
  list reused from run.mse() or the conditioning); they now draw their
  own.

- run.mse() redefined “conscat” with the default settings in the global
  environment at the start of every run, overwriting a user’s rule of
  that name. The fallback of the SPiCT/SAM rules (nonconvHCR) is now
  captured as a rule when they are defined; by default a constant-catch
  rule with the default settings.

- def.hcr.pseudo() failed with “object ‘assessInt’ not found”.

- plotiamse.quant() and the legends of the plotiamse.\* functions used
  set\$hcr for the names of the rules; they now use names(resMSE).

- est.productivity() and est.productivity.stochastic() failed with
  time-varying selectivity or natural mortality (undefined variables,
  and Blim taken from the wrong column). They also paired the distinct
  values of M, Msel and sel by position instead of by year, and failed
  when only some seasons of dat\$M varied. They now estimate one
  production curve per distinct combination of M, Msel and sel over the
  years.

- The SPiCT rules compared class() with “try-error” instead of using
  inherits().

- def.hcr.spict() always fell back to its fallback rule: set.bref()
  exists only in the pubFF branch of spict, and get.TAC() of the
  released spict rejects breakpointB = c(0, NA). The rule now works with
  the released spict; brule = 1 or 2 (biomass reference) need the pubFF
  branch and give a clear error without it.

- The projection ignored year-specific weight at age (it used the first
  year), steepness and R0 (recycled by position), and the
  between-replicate noise of the steepness; it now continues with the
  values of the last historical year. The weight at age observed in the
  projection averaged over all years.

- est.metrics() divided time series by reference points recycled by
  position; with time-varying reference points this mixed up the years.

- est.ref.levels() gave NA reference points with seasonal M.

- check.par() repeated the whole vector instead of extending it with its
  last value; check.dat() gave NA weights for lwb per year with a single
  lwa (and the same for lwaF, lwbF).

- mgcv is now in Suggests: spict::check.inp(), used by the index and
  SPiCT rules, needs it.

- stocklist\$slh: the maturity lengths Lm50/Lm95 (52.7, 57.4 cm)
  exceeded Linf (28.7 cm), so no fish ever matured and Fmsy was at the
  search bound. They are replaced by the L50/L95 of the source table
  (16.3, 20.7 cm).

- get.converged() returned a list with neither names nor the “iamse”
  class, so summary() did not dispatch to summary.iamse() and the
  plotiamse.\* functions could not select HCRs by name. It also
  contained a live browser() call on the code path taken when convhcrs
  is a character vector, which stalls a batch job.

- plotiamse.cw(), plotiamse.b() and plotiamse.f() dropped the “iamse”
  class when subsetting with `hcrs`, so the internal summary() call did
  not dispatch and the functions failed with “\$ operator is invalid for
  atomic vectors”.

- summary.iamse() now names its result after the HCRs.

- plotiamse.tradeoff() no longer fails when a metric is undefined: a
  metric with no finite value anywhere draws an annotated empty panel
  and warns, a non-finite xlim/ylim falls back to the automatic limit,
  and non-finite entries in `shade` are ignored. Previously any of these
  aborted the caller with “need finite ‘xlim’ values”.

- run.mse(ncores \> 1) failed with “object ‘’ not found”.
  clusterExport() populates a worker’s global environment, but future
  resets it before every future, so the HCRs never reached the workers.
  They now travel with the future itself. Any parallel run was affected.

- gettacs() and def.hcr.spict() mis-named the sdi columns when more than
  two indices were used (rep(1:nis, each = nis) instead of each = 2).

- print.iamse.cond() reported the fitted log rmse of ESB/ESBmsy without
  removing the level offset when the object was conditioned with target
  = “shape”, which is exactly the offset that target ignores. The rmse
  is now computed against the criterion that was fitted, and the level
  offset is printed separately.

- Changes results: run.mse() mixed up the seasons of natural mortality
  in the projection period when dat\\ns \> 1. dat\\M was extended with
  matrix(rep(, n), ncol = ns), which fills column by column, so the
  seasonal M swapped every other projection year. An M shorter than the
  historical period was only extended up to dat\$ny, not into the
  projection. check.dat() had the same bug: it extended a short M with
  season 1 of the last year for all seasons. Both now repeat the last
  year season by season (new internal pad.M()). Seasonal-M runs with ns
  \> 1 should be re-run.

- run.mse() extended time-varying dat\\sel and dat\\Msel by comparing
  their length with ny \* ns although they hold one element per year.
  With ns \> 1 they were never extended, and the first projection year
  failed with “subscript out of bounds”. They are now extended to ny +
  nysim with the last year.

- run.mse(ncores \> 1) failed with “supplied seed is not a valid
  integer” when set\$seed was not set (check.set() sets it to NA).
  Without a seed, run.mse() now draws one from the current random number
  stream (reproducible after set.seed()), serial and parallel runs use
  the same seeds, and the seed used is returned as attr(res, “seed”).
  Unseeded serial runs therefore no longer reproduce unseeded results of
  earlier versions exactly.

- est.ref.levels() could not run: it used an undefined object (nyref)
  and the old noise settings (set\\noiseF, ...), and returned a list
  where run.mse() needs a data frame with one row per time step. It is
  now est.ref.levels.stochastic() without noise and with a single
  replicate, so both return dat\\ref in the same format. max(fvec) is
  the upper limit of the search for Fmsy; ncores is no longer used.

- Changes results: the reference point simulations (simpop()) started at
  the age structure for F but scaled to the unfished recruitment R0.
  With a stock-recruitment relationship the stock then took centuries to
  settle, so the long-term means were taken while it was still
  adjusting: MSY was about 3% above the long-term surplus production
  that Fmsy maximises, and the reference points depended on
  set\$refYears. simpop() now starts at the equilibrium recruitment for
  F (solved for any stock-recruitment function), including the
  between-replicate errors. Reference points from est.ref.levels() and
  est.ref.levels.stochastic() should be re-estimated.

- est.ref.levels.stochastic() failed unless `ref` included “B0” or
  “ESB0”. Any subset of reference levels now works, and unknown names
  give an error.

- Changes results: the operating model’s historical period (initpop())
  also started at the unfished recruitment, which the burn-in
  (set\\burnin) only partly hid; with burnin = 0 the history started far
  from equilibrium. It now starts at the equilibrium for the initial F
  (closed form for "bevholt", "bevholt2", "ricker" and "average";
  "hockey-stick" and "bent-hyperbola" keep the unfished start), so
  results no longer depend on set\\burnin. sim.hist(), used by
  condition.on.spict(), starts the same way, which is safe for automatic
  differentiation.

- initpop() and sim.hist() floored recruitment differently (initpop()
  only replaced negative values, sim.hist() used max(rec, 1e-10)), so
  they disagreed for a collapsed stock. Both now use max(rec, 1e-10)
  under the same rule.

- Changes results: initpop() used the survey hyperstability parameter
  dat\\beta instead of dat\\recBeta for recruitment and indexed it by
  year, so “ricker”, “bent-hyperbola” and “bevholt2” recruitment were NA
  from the second historical year. advancepop() was not affected.
  initpop() and prep.hist() now use dat\$recBeta.

- Changes results: survey hyperstability was computed two ways.
  initpop() with set\\surveyBeforeRec = TRUE used q \* B^beta, while
  initpop() with surveyBeforeRec = FALSE (the default) and advancepop()
  used q \* sum(B_as^beta), raising each age-season group to the power
  before summing, which depends on how the biomass is split into groups.
  All now use q \* B^beta. Only runs with dat\\beta != 1 are affected;
  note that stocklist\$mlh sets beta = 0.71.

- Changes results: in the projection, total mortality was NA until the
  TAC of the year set the fishing mortality, so everything computed in
  the assessment season before that was NA in every projection year:
  survey observations taken before the assessment
  (dat\\surveyBeforeAssessment, TRUE for the first survey by default),
  the start-of-year SSB (SSBfinal), and pre-recruitment mortality with
  dat\\pzbm \> 0. The fishing mortality at the end of the previous year
  now applies until the TAC is set, as it already did for the spawning
  stock in season 1. HCRs that use the first survey (the index rules,
  and the SPiCT rules, which drop NA observations) only saw the
  historical values of that survey and ignored it from the second
  projection year on.

- set\\assessmentTiming \> 1 failed with ns \> 1 ("subscript out of
  bounds"). Advice given in season k now covers one year from that
  season (seasons k, ..., ns of the advice year and 1, ..., k-1 of the
  next): until the advice, the fishing mortality of the previous advice
  applies (in the first projection year, the seasonal pattern of the
  last historical year), and the TAC is converted to F over that period,
  including the recruitment of the next year. Previously, seasons before
  the advice were unfished, the F/Fmsy passed to the HCR covered the
  wrong seasons, reference levels were indexed by year + season, and the
  stock-recruitment breakpoint was read from dat\\pb (always NULL). Runs
  with assessmentTiming = 1 (the default) are unchanged. Invalid timings
  now raise an error in run.mse().

- predCatch(), used to convert a TAC to F, computed the spawning stock
  of later spawning seasons from the numbers at the start of the TAC
  period instead of the current numbers. Only affects several spawning
  seasons.

- Changes results: the default historical fishing mortality of
  check.dat() was an effort shape peaking at F = 1 regardless of the
  stock, which drove slow-growing stocks extinct in the historical
  period (the pollack stock of the tutorial ended at a total biomass of
  about 1). It is now scaled to peak at the natural mortality of the
  exploited ages. Runs that use the default dat\$FM without
  est.depletion() start the projection from a different state.

- Changes results: stocklist stocks carried a component `beta = 0.71`,
  apparently a stock-recruitment parameter of the source table, which
  check.dat() took as the survey hyperstability dat\$beta. It has been
  removed; the survey beta of these stocks is now 1. The documentation
  of stocklist now lists the components check.dat() uses.

- def.hcr.index() averaged several surveys value by value with
  do.call(rbind, …), which recycled the shorter series when the surveys
  differed in length (a survey after the assessment has one value less)
  and mixed surveys with different catchabilities. The index ratio is
  now computed per survey and averaged.

- def.hcr.index() and two other HCR templates overwrote the flag for the
  lower stability bound with the check of the upper one, so hitSC was
  never 1.

- def.hcr.conscat(), used as the fallback of the SPiCT rules, warned
  “NAs introduced by coercion” when it received the tacs of another
  rule.

- check.dat() set dat\\depl.quant to "B0", which est.depletion()
  rejects, and never set dat\\depl.prob (the condition tested
  depl.quant), so est.depletion() failed with the defaults. The defaults
  are now “Bmsy” and 0.5.

- est.depletion() printed the depletion probability as a percentage
  without multiplying by 100 (“0.5% quantile”).

- est.metrics() no longer prints the name of every HCR; plotiamse.cw(),
  plotiamse.b() and plotiamse.f() no longer warn when the historical
  fishing mortality has no zero.

### Other changes

- Faster, with identical results for the same seed:
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  about 4 times (sums and means at age with
  [`rowsum()`](https://rdrr.io/r/base/rowsum.html) instead of
  [`by()`](https://rdrr.io/r/base/by.html));
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
  with the empirical rules about 4 times
  ([`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)
  builds its row without
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html)/[`rbind()`](https://rdrr.io/r/base/cbind.html));
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
  3 to 4 times (no multivariate normal draws for noise without a
  standard deviation).

- New setting `set$lengthComps` (default `TRUE`): with `FALSE`,
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  and
  [`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
  do not make the catch and survey compositions at length (`obsCL`,
  `obsIL` are `NULL`), the largest observations, which no rule of iamse
  uses.
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
  with the empirical rules is then about twice as fast; all other
  results are the same.

- [`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
  is about 45 times faster:
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  skips the observations when it returns a single number (`out.opt` 2 to
  6, 30 times faster), the target is found with
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) instead of
  minimising the squared difference with
  [`optimize()`](https://rdrr.io/r/stats/optimize.html) (12 instead of
  19 evaluations per replicate; the F found differs from before by less
  than `tol`), and the replicates can run in parallel (new argument
  `ncores`). A target outside `fmin`/`fmax` gives a warning.

- Documentation: a new article, “The stock object”, describes `dat` and
  what
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  derives; “Get started” is rewritten as a short tour of the workflow;
  the README has an example figure and installs with
  [`pak::pak()`](https://pak.r-lib.org/reference/pak.html); plots in the
  articles have a white background, also in the dark mode of the
  website.
  [`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
  documents its return value.

- The help pages are rendered from markdown
  (`Roxygen: list(markdown = TRUE)`): code, links, lists and emphasis in
  the documentation used to appear as literal backticks and brackets.

- The package has a testthat test suite (tests/testthat), covering the
  fixes above, the equilibrium of simpop() and initpop(), and serial vs
  parallel runs.

- run.mse() warns, independent of `verbose`, when dat\\M, dat\\sel or
  dat\$Msel are shorter than the historical period.

- set\$hcr is validated in run.mse(): duplicated or undefined HCR names
  now raise a clear error, and a named list of HCR functions is accepted
  and converted to names.

- The single-replicate trend line of plotiamse.cw/b/f is dotted by
  default (lty.trend = 3) so that it is distinguishable from the median.
  Pass lty.trend = 1 for the previous appearance.

- obsmod() has been removed. It could no longer run: it read settings
  that no longer exist (set\\CVC, set\\CVI, set\\surveyTimes,
  set\\catchSeasons) and needed the numbers- and F-at-age history
  (hist\\NAA, hist\\FAA) that initpop() does not return, and it ignored
  the survey hyperstability dat\$beta. Catch and index observations are
  generated by initpop() and advancepop().

## iamse 0.1.1

Released 2020-10-30.

### New features

- [`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
  conditions the operating model on a fitted SAM assessment (package
  stockassessment): the historic fishing mortality is fitted to SAM’s
  spawning stock biomass, the selectivity of each year is taken from
  SAM’s F at age (`sel`), the recruitment deviations are fitted to SAM’s
  recruitment (`rec`), and `R0` is scaled to SAM’s level (`rescale.R0`).
  It shares the fitting core with
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
  (whose results are unchanged);
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  extracts the targets, and
  [`plot_iamse_conditioning()`](https://tokami.github.io/iamse/reference/plot_iamse_conditioning.md)
  and [`print()`](https://rdrr.io/r/base/print.html) show the fit.

- First package version
