# Package index

## Package

- [`iamse`](https://tokami.github.io/iamse/reference/iamse.md)
  [`iamse-package`](https://tokami.github.io/iamse/reference/iamse.md) :
  iamse: Intra-Annual Management Strategy Evaluation (IAMSE)

## Data and settings

Validate and expand the life-history inputs (`dat`) and the simulation
settings (`set`); conditions of the projection years.

- [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
  : Parameterise a stock from FishBase
- [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  : Check and complete the life-history data
- [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)
  : Check and complete the simulation settings
- [`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)
  : Conditions of the operating model in the projection
- [`stocklist`](https://tokami.github.io/iamse/reference/stocklist.md) :
  Example stocks

## Reference points and productivity

Deterministic and stochastic reference points, production curves and
depletion.

- [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
  : Estimate reference points
- [`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md)
  : Estimate production curves
- [`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
  : Estimate depletion under alternative fishing mortalities
- [`get_ssb0()`](https://tokami.github.io/iamse/reference/get_ssb0.md) :
  Calculate spawning stock biomass at F = 0 (SSB0)
- [`get_leslie_r()`](https://tokami.github.io/iamse/reference/get_leslie_r.md)
  : Intrinsic growth rate and generation time

## Conditioning

Condition the historic fishing mortality of the operating model on a
SPiCT, SAM or smsR assessment.

- [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
  : Condition an operating model on a SPiCT assessment
- [`check_spict_dat()`](https://tokami.github.io/iamse/reference/check_spict_dat.md)
  : Check that a stock list and a SPiCT fit can be aligned
- [`get_spict_targets()`](https://tokami.github.io/iamse/reference/get_spict_targets.md)
  : Extract annual conditioning targets from a SPiCT fit
- [`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
  : Condition an operating model on a SAM assessment
- [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  : Extract annual conditioning targets from a SAM fit
- [`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md)
  : Condition an operating model on an smsR assessment
- [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md)
  : Extract annual conditioning targets from an smsR fit
- [`print(`*`<iamse.cond>`*`)`](https://tokami.github.io/iamse/reference/print.iamse.cond.md)
  [`print(`*`<iamse.cond.age>`*`)`](https://tokami.github.io/iamse/reference/print.iamse.cond.md)
  : Print a conditioned operating model
- [`spict_reportmode1_ok()`](https://tokami.github.io/iamse/reference/spict_reportmode1_ok.md)
  : Can the installed spict run a management scenario under reportmode
  1?

## Harvest control rules

Built-in rules return objects of class `hcr`; custom rules are made with
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md). Put one or
more rules into `set$hcr` as a list.

- [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)
  [`is_hcr()`](https://tokami.github.io/iamse/reference/hcr.md)
  [`print(`*`<iamse.hcr>`*`)`](https://tokami.github.io/iamse/reference/hcr.md)
  [`print(`*`<hcr>`*`)`](https://tokami.github.io/iamse/reference/hcr.md)
  : Create a harvest control rule
- [`hcr_ids()`](https://tokami.github.io/iamse/reference/hcr_ids.md) :
  Identifiers of harvest control rules
- [`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
  : Define a constant-catch harvest control rule
- [`def_hcr_escape()`](https://tokami.github.io/iamse/reference/def_hcr_escape.md)
  : Define an escapement harvest control rule
- [`def_hcr_index()`](https://tokami.github.io/iamse/reference/def_hcr_index.md)
  : Define an index-based harvest control rule
- [`def_hcr_pseudo()`](https://tokami.github.io/iamse/reference/def_hcr_pseudo.md)
  : Define a harvest control rule with a pseudo assessment
- [`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md)
  : Define a reference harvest control rule
- [`def_hcr_sam()`](https://tokami.github.io/iamse/reference/def_hcr_sam.md)
  : Define a SAM-based harvest control rule
- [`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
  : Define an smsR-based harvest control rule
- [`def_hcr_spict()`](https://tokami.github.io/iamse/reference/def_hcr_spict.md)
  : Define a SPiCT-based harvest control rule
- [`def_hcr_spict_ices()`](https://tokami.github.io/iamse/reference/def_hcr_spict_ices.md)
  : Define an ICES-style SPiCT harvest control rule
- [`est_tac()`](https://tokami.github.io/iamse/reference/est_tac.md) :
  Apply a harvest control rule to the observations
- [`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md) :
  Add a piece of advice to the advice table of an HCR
- [`get_f()`](https://tokami.github.io/iamse/reference/get_f.md) : Solve
  for fishing mortality corresponding to a target TAC

## Running the MSE

- [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) :
  Run a management strategy evaluation
- [`combine_res_mse()`](https://tokami.github.io/iamse/reference/combine_res_mse.md)
  : Combine MSE results run in separate chunks
- [`thin_res_mse()`](https://tokami.github.io/iamse/reference/thin_res_mse.md)
  : Drop the parts of an MSE result that the analysis does not need
- [`summary(`*`<iamse>`*`)`](https://tokami.github.io/iamse/reference/summary.iamse.md)
  : Summarise an IAMSE object

## Performance metrics

- [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
  : Performance metrics of an MSE
- [`est_cons_mets()`](https://tokami.github.io/iamse/reference/est_cons_mets.md)
  : Stability of the performance metrics with the number of replicates
- [`as.data.frame(`*`<met>`*`)`](https://tokami.github.io/iamse/reference/as.data.frame.met.md)
  : Performance metrics as a data frame
- [`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)
  : Converged replicates of an MSE

## Plotting

### MSE results

- [`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md)
  : Overview of an MSE
- [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md)
  : Time series of an MSE
- [`plot_iamse_cw()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md)
  [`plot_iamse_b()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md)
  [`plot_iamse_f()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md)
  : Catch, biomass and fishing mortality of an MSE
- [`plot_iamse_kobe()`](https://tokami.github.io/iamse/reference/plot_iamse_kobe.md)
  : Kobe plot of an MSE
- [`plot_iamse_boxplot()`](https://tokami.github.io/iamse/reference/plot_iamse_boxplot.md)
  : Distributions over replicates
- [`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md)
  : Plot trade-offs between IAMSE performance metrics
- [`plot_iamse_quant()`](https://tokami.github.io/iamse/reference/plot_iamse_quant.md)
  : Plot IAMSE diagnostic / uncertainty quantities

### Operating model

- [`plot_iamse_lh()`](https://tokami.github.io/iamse/reference/plot_iamse_lh.md)
  : Life history of the operating model
- [`plot_iamse_refs()`](https://tokami.github.io/iamse/reference/plot_iamse_refs.md)
  : Reference points
- [`plot_iamse_prod()`](https://tokami.github.io/iamse/reference/plot_iamse_prod.md)
  : Production curves
- [`plot_iamse_conditioning()`](https://tokami.github.io/iamse/reference/plot_iamse_conditioning.md)
  : Diagnostic plots for a conditioned operating model

### Colours and graphical parameters

- [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md)
  [`iamse_col()`](https://tokami.github.io/iamse/reference/iamse_cols.md)
  : Colours of the iamse plots
- [`iamse_par()`](https://tokami.github.io/iamse/reference/iamse_par.md)
  : Graphical parameters of the iamse plots

## Operating model

Population dynamics underlying the simulations.

- [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) :
  Initialise the operating model over the historical period
- [`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
  : Advance the operating model by one year
- [`sim_pop`](https://tokami.github.io/iamse/reference/sim_pop.md) :
  Simulate an age-based population
- [`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md)
  : Equilibrium age-season distribution of a population
- [`baranov()`](https://tokami.github.io/iamse/reference/baranov.md) :
  Baranov catch equation
- [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md) :
  Stock-recruitment function
- [`sbr()`](https://tokami.github.io/iamse/reference/sbr.md) : Spawning
  output and yield per recruit
- [`f_pat()`](https://tokami.github.io/iamse/reference/f_pat.md) :
  Patterns of historical fishing mortality

## Noise and uncertainty

- [`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md)
  : Generate (auto-correlated) log-normal noise
- [`get_errs()`](https://tokami.github.io/iamse/reference/get_errs.md) :
  Noise of one replicate or time step
- [`mu_conv()`](https://tokami.github.io/iamse/reference/mu_conv.md) :
  Log-scale mean of a log-normal distribution
- [`sd_conv()`](https://tokami.github.io/iamse/reference/sd_conv.md) :
  Log-scale standard deviation of a log-normal distribution
