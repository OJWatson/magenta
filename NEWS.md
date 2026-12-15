## magenta 1.6.1

* `microscopy_detected()` now counts ages 2 to 10. Its lower age bound called
  `age_brackets()` instead of indexing the argument, so it counted ages 0 to 10.
* `site_to_pipeline()` sets `itn_cov` to the net use malariasimulation realises from
  the site's net distributions, not the site's stated use. With several distributions
  a year malariasimulation reaches only about two thirds of the stated use (Busia
  urban 2000-2024: 0.28 against 0.42), and the site's EIR is calibrated at the
  realised use. Since 1.6.0 gave nets their full effect, the stated use left magenta
  well below malariasimulation from 2012 at the Kenya sites. The net life for the
  constant clock (`ITN_interval`) is now chosen so that the mean net efficacy equals
  that of nets in use in malariasimulation. Sites without net distributions use the
  stated use and the retention half-life as before. Needs the netz package.

## magenta 1.6.0

* Bed nets and spraying now lower the number of mosquitoes and the share of their
  bites taken on humans in the individual model, as they do in the deterministic
  model. Before, interventions reached the individual model only through the mosquito
  death and feeding rates, so mosquitoes died younger but their number stayed fixed
  and the share of bites on humans stayed at `Q0`, which left 1.4-1.9 times more
  transmission than the deterministic model. The deterministic model now also tracks
  the mosquito population without interventions, and `mu_fv_create()` returns the
  adult density relative to it (`rel_mv`) and `Q` for each day. The individual model
  scales its daily mosquito number by `rel_mv`, on top of seasonality, and allocates
  bites with `Q`.
* Every run with nets or spraying gives different outputs from 1.5.5. Runs without
  them give the same outputs for the same seed.

## magenta 1.5.5

* The fitness cost of resistance is now applied for every resistance locus. Since 1.0
  the cost table was indexed without the last resistance locus, so with one locus no
  cost was ever applied, and with several the last locus carried no cost. Loci that
  are not next to each other on the barcode are now read correctly too. Runs with a
  cost below 1 at the last resistance locus give different outputs from 1.5.4.
* `drug_list_create()` now builds the cost table for a single resistance locus, which
  used to fail with "invalid 'times' argument".
* `drug_create_default_no_resistance()` now gives an lpf value for both genotypes at its
  resistance locus. Its table had one value, so with `resistance_flag = TRUE` a strain
  carrying the allele at locus 0 read past its end. The drug is now a list like the
  others, not a one-row data frame. `drug_list_create()` stops if a drug does not have
  `2^length(barcode_positions)` lpf values.
* The Resistance vignette is rebuilt, so its fitness cost comparison now includes the
  cost at the last locus (plasmepsin).

## magenta 1.5.4

* Two options, both off by default, to run magenta as malariasimulation does, passed
  through `pipeline()` to `model_param_list_create()`:
  * `biting_groups = n` puts each person in one of n biting heterogeneity groups, drawn
    with the weights of the n-point Gauss-Hermite quadrature, and gives them that
    group's relative biting rate, in place of a draw from the lognormal. The
    equilibrium uses the same n groups, so a person starts in their own group's state.
    Newborns keep the biting rate of the person they replace, as before.
  * `bite_once_a_day = TRUE` draws for infection only on a person's first infectious
    bite of a day, so they are infected with probability b however many bites they
    get. Later bites still count as bites.
* With both off, runs give the same outputs as 1.5.3 for the same seed.

## magenta 1.5.3

* New loggers by age: `Infections_by_age`, `Clinical_by_age`, `Severe_by_age` and
  `Treated_by_age` (per day over the logging period) and `N_by_age` (mean number of
  people), in bands starting at `Age_band_breaks` (days). The bands are set with
  `age_band_breaks` (years) in `housekeeping_list_create()`, by default
  `c(0, 1, 2, 5, 10, 15, 20, 40)`, and states saved before this use the default.
  No other outputs change.

## magenta 1.5.2

* Severe cases are drawn: each new infection is severe with probability theta, as in
  malariasimulation, in place of logging the expected number (the sum of theta). The
  mean is unchanged but `Severe` and `Severe_05` now carry the run-to-run noise of
  real counts, and the extra draw changes the random stream, so runs with the same
  seed give different outputs from 1.5.1.

## magenta 1.5.1

* Mutation under treatment no longer reads past the end of a drug's resistance loci, and
  the loci are sorted before use, so the treated mutation rate only ever applies at the
  drug's own loci.

## magenta 1.5.0

* Severe malaria: acquired and maternal severe immunity (`IVA`, `IVM`) as in
  Griffin et al. 2015, `Severe` and `Severe_05` loggers, and `severe_rates()`
  and `severe_outcomes()`.
* Infection, immunity boosting, maternal immunity and mosquito biting brought
  in line with malariasimulation (see the Equivalence vignette). This changes
  model outputs.
* Run from Imperial's malariasimulation site files with `site_to_pipeline()`,
  `site_ft()` and `site_seasonality()` (see the "Running from a site file"
  vignette). Only treatment, bed nets and IRS are used.
* `pipeline()` and `equilibrium_init_create()` take `seasonality` directly.
* New `itn_decay_clock` in `model_param_list_create()`: "breakpoint" (the
  default, as before), "campaign" or "constant".
* `drug_create()` and the `drug_create_*()` functions are exported.

Behaviour changes and bug fixes:

* `itn_half_life` and `irs_half_life` now take effect (defaults unchanged).
* Non-malarial fevers in uninfected people only give drugs to those who seek
  treatment (`ft`).
* `ft = 0` no longer runs as `ft = Inf`.
* `Q0`, `mu0` and the infection and immunity parameters are now read by the
  individual model on a fresh start, not only from saved states.
* A `seasonality` argument now reaches the individual model.
* Initially infected people can realise new infections, and `ICM_init` is
  kept in saved states.

## magenta 1.3.8

* New vignettes: `Loggers`, `DrugStrategies` and `NewDrugs`. `Resistance` and
  `Introduction` rewritten, and vignette sources moved to `vignettes_src/`.
* Bug fix to initialisation that caused resistance simulations to crash during
  the LPF calculation.
* Bug fix to the asymptomatic discount in the LPF calculation, which was
  computed with integer arithmetic and so never applied.
* Gametocyte sterilisation now applies to artemisinin sensitive strains, as
  documented, rather than resistant ones.

## magenta 1.3.7

* Fix to saved state initialisation of barcode bitset sizing on Windows

## magenta 1.3.6

* Reloading models saved to file working again
* New function `update_saved_state_barcode_plaf` to update plaf in saved simulation

## magenta 1.3.5

* Seasonality patch so that admin and country name specification to `pipeline`
correctly creates seasonal simulations.

## magenta 1.3.4

* Non-malarial fevers were not going through correct drug allocation so could not
track who was getting what drug when it was an NMF.

## magenta 1.3.3

* Prophylaxis fixes. Individuals who failed treatment and recrudesce were not getting
full duration of prophylaxis previously (short by a couple days) 

## magenta 1.3.2

* NMF fixes. Individuals not infected who are treated due to NMF go straight to 
an elongated prophylaxis. 

## magenta 1.3.1

* Importations can have same barcode as PLAF via `island_imports_plaf_linked_flag`

## magenta 1.3.0

* Major changes inplace for simulating resistance

## magenta 1.2.0

* Documentation for base model
* `dde::dopri` fix that caused deterministic model to fail below very small EIR

## magenta 1.1.0

* New `param_list_simulation_finalizer_create` used within `pipeline` to return Rcpp memory

## magenta 1.0.0

* New major version for stable base model for publication. Versioning now incremental. 
* New version fixes minor changes to historic strain clearing in resistance

## magenta < 1.0.0

* Iterative testing with versioning only used for distinguishing testing on cluster
