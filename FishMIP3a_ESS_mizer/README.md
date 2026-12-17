# FishMIP 3a Eastern Scotian Shelf mizer model

A mizer/therMizer model of the eastern Scotian Shelf (NAFO 4VsW) for FishMIP
3a: 19 fish species and grey seals, run from 1861 to 2010.

- **Fish.** 19 species, calibrated to survey biomass and landings for
  1978-1981.
- **Climate.** Temperature in two depth layers and the plankton resource
  come from GFDL-MOM6-COBALT2, year by year.
- **Fishing.** Four gears follow the effort forcing. From 1993 cod,
  haddock, pollock and redfish are fished at their own rates, set from
  their landings (see "Fishing after 1993").
- **Seals.** Seal numbers are forced by observed counts of the herd, year
  by year. Seal feeding is modelled.

## Simulations

Four simulations, 1861-2010. The FishMIP 3a protocol (Ortega-Cisneros et
al. 2025) asks for the first row: observed climate (`obsclim`) with fishing
(`histsoc`) and without fishing (`nat`). We added the second row, with seals
held constant at their low 1961 number.

| | With fishing (`histsoc`, effort forcing) | Without fishing (`nat`) |
|---|---|---|
| **Seals follow observed counts** | Historical run. Compared with observations. | No fishing. |
| **Seals held at their 1961 number** (added) | No seal recovery. | No fishing, no seal recovery. |

- Climate forcing (temperature and plankton) is the same in all four.
- Seals were few in 1961 because they had been hunted. "Held at 1961" means
  no seal recovery, not a natural state.

A coexistence check was also carried out by running the model out to 2100
under constant environmental and fishing conditions after 2010 to ensure
that seals and all fish species persist, with and without fishing
(`tests/check_coexistence_to_2100.R`).

## Starting point

The mizer model of the eastern Scotian Shelf in Adekoya et al. (2026). It
has no temperature effects (pre-therMizer).

Step 01 reads that model and sets up therMizer, using the GFDL
plankton resource and species' thermal ranges to inform their performance
curves (fish only). The later steps adjust the fish community, add seal
feeding, fit to observations (survey biomass and landings), and run the
model simulations.

## Run it

From the top folder of the repository, in order:

```bash
Rscript FishMIP3a_ESS_mizer/00a_prepare_temperature.R
Rscript FishMIP3a_ESS_mizer/00b_build_plankton_resource.R
Rscript FishMIP3a_ESS_mizer/00c_set_depth_use.R
Rscript FishMIP3a_ESS_mizer/01_set_thermizer_fish_community.R
Rscript FishMIP3a_ESS_mizer/02_adjust_fish_community.R
Rscript FishMIP3a_ESS_mizer/03_add_seal_feeding.R
Rscript FishMIP3a_ESS_mizer/04_calibrate_seal_diet.R
Rscript FishMIP3a_ESS_mizer/05_fit_to_observations.R   # optional: results are kept in fitted_values/
Rscript FishMIP3a_ESS_mizer/06_run_model.R
Rscript FishMIP3a_ESS_mizer/07_score_and_plot.R
Rscript FishMIP3a_ESS_mizer/08_write_fishmip_outputs.R
```

About 20 minutes on 12 cores; about 10 without step 05.

Needs R 4.5 with mizer 3.4, therMizer 1.1, dplyr, tidyr, ggplot2 and
optimParallel (versions in `renv.lock` in this folder); steps 00a and 00b
also need Rarr,
arrow and jsonlite.

Inputs, all in `inputs/` (copied in by `inputs/make_inputs.R`):

- `adekoya_2026_model.rds`: the Adekoya et al. (2026) model.
- `species_thermal_ranges_and_growth.csv`: thermal ranges and growth rates.
- `effort_forcing_1861_2010.csv`: effort forcing.
- `survey_biomass.rds`, `landings.rds`: observations.
- `grey_seal_counts.csv`, `grey_seal_from_paper2.rds`: observed seal counts
  and the seal's starting parameters.

Still read from outside this folder, because of their size (41 MB): the raw
GFDL-MOM6-COBALT2 output and WOA climatology in `Gfdl_temp forcing/` and
`Gfdl_Plankton Forcing/`, used only by steps 00a and 00b.

## Steps

| Step | Script | What it does |
|---|---|---|
| 00a | `00a_prepare_temperature.R` | Prepare the temperature forcing: bias-correct GFDL against WOA, average to two depth layers, add the years before 1961. |
| 00b | `00b_build_plankton_resource.R` | Build the plankton resource: GFDL plankton to wet weight, then a size spectrum for each year. |
| 00c | `00c_set_depth_use.R` | Set where each species lives in the water column. |
| 01 | `01_set_thermizer_fish_community.R` | Read the pre-therMizer model. Add thermal ranges. Set up therMizer with GFDL temperature and plankton. Set adult natural mortality. Recalibrate the fish to the GFDL resource. |
| 02 | `02_adjust_fish_community.R` | Reset seven calibration targets. Raise sand lance and herring. Set sand lance maturity to age 2. Lower fishing mortality on pollock, silver hake and witch flounder. Calibrate dogfish catch to its typical landings. Set skate fishing and adult mortality from the winter skate stock assessment. Fix two diets. |
| 03 | `03_add_seal_feeding.R` | Remove the seal gear. Add the grey seal as the 20th species in the model (19 fish plus the seal). It eats all 19 fish and the resource; nothing eats or catches it. Its numbers are forced by observed counts (step 06), not modelled. Extend the size range from 110 kg to 337 kg to hold it. Widen the therMizer inputs; the seal gets almost no temperature response (its search rate moves within 2%). |
| 04 | `04_calibrate_seal_diet.R` | Calibrate what the seal eats and how much: prey size, measured metabolism, diet shares, 28% of food from invertebrates. Cut the largest seal to 200 kg. |
| 05 | `05_fit_to_observations.R` | Fit the seal's preference for three fish to survey biomass and landings, 1970-2004. Nothing else is fitted to the time series. |
| 06 | `06_run_model.R` | Run the four simulations, 1861-2010. Seal numbers are forced by observed counts each year from 1961 (`R/run_model.R`). |
| 07 | `07_score_and_plot.R` | Score against observations (2005-2010 held out). Compare the seal diet with scats. Plot. |
| 08 | `08_write_fishmip_outputs.R` | Write the 21 FishMIP output variables for the two protocol simulations (with and without fishing), and plot each against observations. |

## Files

- `settings.R`: every number, with its source. Start here.
- `R/run_model.R`: runs the model through the years (steps 05 and 06).
- `R/seal_energetics.R`, `R/seal_prey_switching.R`,
  `R/starvation_mortality.R`, `R/seal_pup_survival.R`,
  `R/seal_predation_on_skates.R`: the five additions to mizer. Each is
  explained at the top of its file.
- `R/seal_diet_data.R`: scat diets from Sable Island.
- `inputs/`: every input file except the raw GFDL output (listed above).
- `fitted_values/`: the values fitted in step 05.
- `tests/check_coexistence_to_2100.R`: the coexistence check. Not part of the
  FishMIP 3a runs.
- `forcing/`: the temperature, plankton resource and depth-use files made by
  steps 00a to 00c.
- `fishmip_output/`: the FishMIP output files, with and without fishing.
- `load_and_run.R`: load the calibrated model and run it. The shortest way
  in; see "Pick up this model" at the end.
- `output/`, `figures/`: what the scripts write. Two `.rds` files are kept
  in git: the calibrated model (`output/calibrated_model.rds`) and the four
  simulations (`output/four_runs.rds`). The model at the earlier steps is
  not kept; rerun the steps to rebuild it.

## Fishing after 1993

All trawl species share one effort series. After the 1993 closure it falls
to 0.086 of its 1978-1981 level, because it follows the fleet that fished
cod and haddock. But the closure was by species: cod and haddock were
closed, while pollock and redfish went on being landed.

For these four species the catchability from 1993 is multiplied by

```
change in (landings / survey biomass), 1994-2010 against 1978-1981
------------------------------------------------------------------
change in trawl effort over the same periods (0.086)
```

so that fishing mortality falls by as much as the landings rate did.

| Species | Landings / survey, relative to 1978-1981 | Catchability from 1993 |
|---|---|---|
| Cod | 0.017 | x0.20 |
| Haddock | 0.007 | x0.08 |
| Pollock | 0.202 | x2.37 |
| Redfish | 0.454 | x5.31 |

Nothing is fitted. Two cautions:

- The factors use the same landings and survey series that the model is
  scored against, so catch for these four species after 1993 is not an
  independent test.
- The other trawl species keep the shared effort series. Choosing these
  four is a judgement: they are the two closed stocks and the two that kept
  a directed fishery.

## Skates

Calibrated to their 1978-1981 landings, thorny and winter skate were fished
at 0.01 a year and nothing but a fixed background mortality removed the
adults. They stayed flat while the survey fell to a tenth. Three things are
now taken from the stock assessment of winter skate in 4VW (Swain et al.
2006; DFO 2006) and the assessment of the skate fishery (Simon & Frank
1995).

- **Fishing in 1978-1981: 0.075 a year.** Skate landings are a fraction of
  the catch: incidental catches did not have to be reported, and the fall in
  reported landings in 1977 is put down to misreporting. The assessment,
  which counts discards, has an exploitation rate of 0.05 to 0.10 a year in
  the 1970s and 1980s. With the effort forcing the model gives about 0.11 in
  the 1970s and 0.06 in the 1980s. The model's skate catch is therefore
  about five times the landings in 1978-1981, and it counts discards.
- **Directed fishery, 1994-2004: 0.1 a year.** A fishery for skate wings
  began in 1994, mostly on Banquereau. The bottom trawl effort forcing does
  not carry it. The assessment has fishing mortality near 0.1 in 2000-2004;
  landings over survey biomass for the two skates in 1994-2004 is 0.08.
- **Adult mortality rises with seals, but by less than published.** The
  assessment found the natural mortality of adult winter skate rose from
  0.06 a year in the 1970s to 0.13 in the 1980s and 0.31 in 1990-2004, in
  step with grey seal numbers. The model's seal eats prey of about 20 g, so
  it takes almost no adult skate through its feeding. Mature skates are
  instead given a mortality of

```
0.062 a year  +  0.0005 a year for every thousand seals in the model
```

  The straight line through the three published values, against the seals
  feeding in the region, is 0.062 + 0.00335 for every thousand seals. With
  that line both skates are lost by 2100 at the present number of seals,
  which is what the assessment expects (no recovery at the present adult
  mortality, even with no catch). The coexistence check asks that every
  species persists, so the seal effect is cut to 0.0005: the largest value,
  in steps of 0.0001, at which both skates settle by 2100. This gives winter
  skate an adult mortality of 0.10 at the seals of 1990-2004, against the
  published 0.31.

Thorny skate has no assessment for this region. It is fished as winter
skate is, keeps its own background mortality, and is given the same
mortality for every thousand seals. This is by analogy.

The assessment's authors note that the rise in adult mortality could
instead be catch that was never recorded, such as bycatch in the scallop
and clam fisheries.

## How fish are treated

- **Calibration.** Each species is scaled to a target biomass for
  1978-1981, with catch matched to landings (dogfish and the skates
  excepted; see below and "Skates"). For 12 species the target is
  that of Adekoya et al. (2026), close to the mean survey biomass. Step 02 changes
  the other seven (table below).
- **Temperature.** therMizer scales each species' feeding and metabolism
  with the temperature of the layers it lives in.
- **Functional response.** mizer's Type II response to total food.
- **Dogfish catch.** Spiny dogfish is mostly bycatch. Its catch is
  calibrated to its median landings for 1970-2004 (0.03 kt), not to
  1978-1981, which holds two exceptional years (0.73 and 0.94 kt). Calibrated
  to those, it was fished down to almost nothing before 1961.
- **Starting state.** The model runs 1861-1960 as a lead-in, and 1961 starts
  from wherever that leaves each stock. No starting state is fitted.
- **Starvation.** A fish that cannot cover its metabolism dies at a rate set
  by its energy deficit.

### Calibration targets changed in step 02

Biomass in kt, 1978-1981.

| Species | Survey | Target in step 01 | New target | Why |
|---|---|---|---|---|
| Sand lance | not well sampled by trawl (raw: 0.06) | 8.2 | 6,000 | Raised to feed the seals. A fixed number. Assumed. |
| Herring | not well sampled by trawl (raw: 0.17) | 6.1 | 700 | Raised to supply the landings. A fixed number. Assumed. |
| Silver hake | 38.8 | 31.3 | 154 | Landings (87 kt a year) exceed the survey. Raised until the catch needs a fishing mortality of 0.6. |
| Pollock | 23.8 | 13.6 | 50.5 | Landings (23 kt a year) match the survey. Raised until the catch needs a fishing mortality of 0.5. |
| Witch flounder | 4.9 | 4.7 | 7.0 | Raised until the catch needs a fishing mortality of 0.3. |
| Redfish | 89.7 | 45.0 | 90 | Put back to the survey mean. |
| Longhorn sculpin | 10.4 | 7.8 | 10.4 | Put back to the survey mean. |

## How seals are treated

- **Numbers.** Each year from 1961 the seals are set to the observed count of the
  Sable Island and Eastern Shore herd, times 0.62: the share of the herd's
  feeding that is in the region (O'Boyle & Sinclair 2012). After the last
  count (2021) they stay at the average of the last eight counts.
- **Same approach to seal numbers as the cod assessment models.** Neuenhoff
  et al. (2019) and Rossi et al. (2024) also take seal numbers from outside
  the model, as herd abundance times the share of time seals spend in the
  area, with no effect of cod on seal numbers. Those models assume a Type II
  response for seals eating cod; here it is Type III.
- **No population dynamics.** Within a year the seals grow, breed and die,
  but this only keeps their mix of sizes sensible. It does not change how
  many there are. Before 1961 they stay near their 1960 number (about
  1 thousand feeding in the region).
- **Energy.** Each seal needs 1.7 times Kleiber's basal metabolic rate
  (Sparling & Fedak 2004).
- **Prey size.** Every seal prefers prey of about 20 g.
- **Functional response.** Multispecies Type III, exponent 1.5 on every
  fish prey (see "Seal equations").
- **Invertebrates.** 28% of seal food comes from the resource spectrum
  (Bundy 2004).
- **Adult skates.** Mature skates die faster the more seals there are (see
  "Skates"). This is outside the seal's feeding: the skate removed is about
  3 kt a year in 2010 and is not added to the seals' food.
- **Starvation.** A fish or seal that cannot cover its metabolism dies at a
  rate set by its energy deficit.

## Seal equations

`N(w)` is the number of seals at body weight `w` (16 to 200 kg). Values in
brackets are those used.

**1. Numbers are forced.** At the start of each year `y` from 1961:

```
N(w)  <-  N(w) * 0.62 * C_y / (total number of seals in the model)
```

`C_y` is the observed count. This sets the total and keeps the mix of sizes.

**2. Within the year, seals grow, breed and die** as any mizer species:

```
dN/dt + d(g N)/dw = -mu N
```

These births and deaths change the mix of sizes during the year. They do not
carry over into the total, which is reset at the start of the next year.

**3. Food encountered** by a seal of weight `w`:

```
E(w) = a(w) * [ p_R * B_R  +  sum over fish j of p_j(t) * B_j ]

B_j    = biomass of prey j weighted by the sizes seals eat:
         weight on prey of w_p grams = exp( -(ln w_p - ln 20)^2 / (2 * 1.5^2) )
p_j(t) = p_j * ( B_j now / B_j in 1978-1981 )^0.5      prey switching
```

`a(w)` is the search rate, `p_j` the preference for prey j, `p_R` the
preference for the resource (no switching).

**4. Intake** levels off at a largest intake `h w^0.75` (h = 390):

```
f(w)     = E / (E + h w^0.75)
eaten(w) = (1 - f) * E
```

Steps 3 and 4 together are the multispecies Type III response. A seal's
intake of fish species j, with m = 1.5 and `a_j = a(w) * p_j`:

```
                 h * a_j * B_j^m
C_j = ------------------------------------------------
       h + a_R * B_R + sum over fish k of a_k * B_k^m
```

(`h` here is the largest intake `h w^0.75`, and `B` is relative to 1978-1981.)

With exponent 1 this is mizer's Type II response, which the fish keep. In
1978-1981 the two are the same, so switching does not disturb the
calibration. The exponent 1.5 is the value Smout et al. (2014) used, from
experiments with captive seals; their model with 1.5 fitted UK grey seal
diets far better than 1. It is not fitted here. Plain Type II was tried:
seals removed yellowtail flounder and longhorn sculpin.

**5. Energy left after metabolism**, as grams of seal body a year:

```
e(w) = [ 0.8 * eaten(w) - M(w) ] * 5.5 / 15

M(w) = 1.7 * 293 kJ a day * (w in kg)^0.75 * 365 / 5.5     grams of fish a year
```

0.8 is the share of food energy a seal can use; 5.5 and 15 kJ/g are the
energy in fish eaten and in seal tissue.

**6. Growth and births.** `psi(w)` is the share of energy an adult puts into
breeding (0 below 150 kg):

```
growth  g(w) = e * (1 - psi)
pups born    = r / (2 * 16 kg) * total over seals of  psi * e * N
pups joining = pups born * 0.74 * ( 1 - (pups born / 80,000)^2.4 )
```

`r` is the reproductive efficiency (0.0027).

**7. Deaths.** Nothing eats or catches seals. They die at a background rate
and, if they cannot cover their metabolism, of hunger:

```
mu(w) = 0.026 a year  +  max(-e, 0) / (0.3 * w)
```

**8. Mortality seals cause on prey j** at prey weight `w_p`:

```
mu_j(w_p) = p_j(t) * (weight on w_p from step 3) * total over seals of (1 - f) * a(w) * N(w)
```

**9. Mortality seals cause on mature skates**, with `S` the thousands of
seals in the model. Winter skate:

```
mu = 0.062 a year + 0.0005 * S
```

Thorny skate: its background mortality `+ 0.0005 * S`.

**Temperature.** Seals are warm-blooded. Their metabolism does not follow
water temperature. therMizer's scaling of their search rate is cancelled at
1978-1981 temperatures and stays within 2% of that in every year.

## Results

Score: the mean over 16 species of each species' mean squared difference in
log10 between model and observations. Lower is better.

| | Biomass | Catch |
|---|---|---|
| 1970-2004 (fitted) | 0.283 | 0.354 |
| 2005-2010 (held out) | 0.402 | 0.692 |

**Biomass against the survey**, historical run. Black points: survey.

![figures/biomass_historical_run.png](figures/biomass_historical_run.png)

**Catch against landings**, historical run. Black points: landings.

![figures/catch_historical_run.png](figures/catch_historical_run.png)

**Biomass in the four simulations.** Grey seals in thousands feeding in the
region.

![figures/biomass_four_runs_1961_2010.png](figures/biomass_four_runs_1961_2010.png)

- No species is lost by 2010 in any of the four simulations.
- **Caveat on the held-out catch score.** The skates' catch is scored
  against landings, which are a fraction of their catch (see "Skates"). In
  2005-2010 each skate has one year of landings (2006: 3.4 t of thorny
  skate and 0.2 t of winter skate), against a model catch of 84 t and 17 t.
  Without the two skates the held-out catch score is 0.343, not 0.692.
  Step 07 prints both.
- Cod averages 134 kt over 2005-2010 (survey 129 kt) and is 99 kt in 2010
  (survey 119 kt).
- With seals held at their 1961 number, fished cod recovers to about
  1,900 kt by 2010.
- Seals get 1.14 times the food their metabolism needs in 2010.
- Thorny skate falls from 87 kt in 1970-1976 to 45 kt in 2000-2010 (survey
  117 to 12 kt); winter skate from 14 to 9 kt (survey 18 to 2 kt). Most of
  the fall is the directed fishery of 1994-2004: with seals held at their
  1961 number the two end at 50 and 11 kt.
- Coexistence check: no species is lost by 2100 in any of the four
  simulations, under constant environmental and fishing conditions after
  2010. Cod settles at 29 kt with seals at their present number.

## FishMIP outputs

Step 08 writes 21 variables for each of the two protocol simulations, as two
files each: the experiment period (1961-2010) and the years before it
(1861-1960). File names follow the protocol, for example
`mizer_gfdl-mom6-cobalt2_obsclim_histsoc_default_tcb_eastern-scotian-shelf_annual_1961_2010.csv`.

Where the outputs differ from the protocol (for the model template):

- **Yearly, not monthly.** The model's forcing is yearly. Values are for the
  start of each year; catch is in grams per square metre a year.
- **Fish only.** The grey seal is left out of every variable. Its numbers
  are forced by observed counts, so they are an input, not a result.
- **Years before 1961.** The model starts in 1861, not 1841. It repeats the
  first ten years of the observed climate (1961-1970), not the control
  climate, and uses the effort forcing from 1861.
- **Industrial catch (tic)** is a copy of total catch. The model has one
  fishery and no artisanal sector.
- **Effort.** The regional effort forcing is used, by gear. From 1993 four
  species are fished at their own rates (see "Fishing after 1993").
- **Calibration** uses observations to 2004 only; 2005-2010 are held out.
- **Groups.** Pelagic: herring, capelin, sand lance. Demersal: the other 16.
  Length classes go by each species' largest length. Biomass totals count
  each species above its survey cutoff weight.

The variables are plotted below for 1961-2010. Black points are
observations: survey biomass for the demersal groups and landings for catch.
Pelagic biomass has none, because sand lance, herring and capelin are not
well sampled by trawl.

**Totals:** biomass and catch, all fish, pelagic and demersal.

![figures/fishmip_totals.png](figures/fishmip_totals.png)

**Biomass by length class** (largest length of each species).

![figures/fishmip_biomass_by_length_class.png](figures/fishmip_biomass_by_length_class.png)

**Catch by length class.**

![figures/fishmip_catch_by_length_class.png](figures/fishmip_catch_by_length_class.png)

**Biomass and catch by body weight.**

![figures/fishmip_by_weight_class.png](figures/fishmip_by_weight_class.png)

## Assumptions

Set in `settings.R`. Check these first when judging the model.

- **Sand lance 6,000 kt, herring 700 kt.** Neither is well sampled by
  trawl, so the targets are scaled far above the survey, in effect assuming
  very low catchability. The two numbers are fixed in `settings.R`; they are
  not worked out from the survey and a catchability estimate. Against the
  raw survey for 1978-1981 (sand lance 0.06 kt, herring 0.17 kt) they imply
  the trawl catches about 1 part in 100,000 of the sand lance and 1 in 4,000
  of the herring. 6,000 kt is the smallest sand lance stock tried (after
  1,600 and 3,000 kt) that the seals of 2010 do not eat down.
- **Sand lance is half of the fish seals eat.** The scat diets (about 0.7)
  are all from Sable Island. The shelf-wide figure is read from a figure in
  Bundy (2005).
- **Fishing mortality in 1978-1981:** pollock 0.5, silver hake 0.6, witch
  flounder 0.3. None has an accepted assessment for those years.
- **Thorny skate is treated as winter skate is.** Its fishing mortality and
  its mortality from seals are winter skate's; nothing is published for it
  in this region.
- **Seal effect on mature skates:** 0.0005 a year for every thousand seals,
  about a seventh of what the winter skate assessment implies. Set so that
  the skates persist to 2100, not from data.
- **Skate fishing mortality:** 0.075 a year in 1978-1981 and 0.1 a year in
  the directed fishery of 1994-2004, for all fully selected sizes. The
  second is published for 2000-2004 only.
- **Sand lance reproduction level:** 0.98.
- **Energy values:** fish eaten 5.5 kJ/g, seal tissue 15 kJ/g. Body reserves
  for starvation: 0.1 of body weight for fish, 0.3 for seals.
- **Pup crowding exponent:** 2.4, the value fixed in the DFO assessment of
  2017 (Hammill et al. 2017, after Trzcinski et al. 2006). The 2023
  assessment uses a different form with an estimated shape. This only
  affects the seals' mix of sizes, not their number.

## Additional notes

Most important first.

- **The sand lance stock is assumed, and the model leans on it.** 6,000 kt
  is about four fifths of the fish biomass in the model and about half of
  what seals eat.
  It is not measured.
- **The skates decline about half as far as the survey.** Thorny skate ends
  3.8 times its survey in 2005-2010 and winter skate 8 times. The seal
  effect that would close the gap (the published one) loses both skates by
  2100, so the smaller value is used; see "Skates". The model's skates
  cannot bear the mortality the assessment estimates. Either the model's
  skates are not productive enough, or the stocks are in fact not viable at
  present seal numbers, as the assessment concludes.
- **Several stocks do not decline after 1990 as observed:** haddock,
  monkfish and the hakes. This is most of the error in the held-out years
  (biomass score 0.402). Monkfish rises in the model while the survey falls
  to a thirtieth; it ends 17 times its survey.
- **No fitted starting state.** An earlier version multiplied each species'
  abundance in 1961 by a fitted factor. It was dropped: the factors wore off
  within a decade or two, and for the skates and monkfish that wearing-off
  was the only decline the model showed.
- **Cod is low with seals at their present number:** 29 kt by 2100 in the
  coexistence check.
- **Yellowtail flounder and longhorn sculpin end below their surveys:**
  about a quarter and a third in 2005-2010.
- **Pollock's seal preference** (multiplied by about 90 in step 05) rests on
  one survey series.
- **The preference fit depends on its start.** Started from no change it
  stalls, so it starts from values found in two wider preliminary fits
  (`settings.R`).
- **Halibut catch is 1.2 to 1.8 times the landings.**
- **Prey are too small for cod and plaice.** Cod eaten average 65 g, against
  201 g in scats.
- **Seal ration.** Each seal eats 2.04 t of fish a year in 1978-1981 and
  1.76 t in 2010. Published figures for comparison:
  - 1.73 t a year (Mohn & Bowen 1996).
  - 2 t a year, the most a seal eats, fixed in the cod models of Neuenhoff
    et al. (2019) and Rossi et al. (2024), after Benoit et al. (2011).
  - 346 kt eaten by seals in 4VsW in 2010 (O'Boyle & Sinclair 2012); the
    model's seals eat 306 kt of fish in the region that year.

  So the fish ration is consistent with these. Two cautions. The model's
  seals also eat invertebrates (28% of their food in 1978-1981), so their
  total food is higher, about 2.8 t each. And the ration is not set the way
  step 04 intends: it aims for seals to reach maturity size at age 5, but
  also keeps them at no less than 1.2 times their metabolic need, and that
  floor sets the amount. Seals mature at 3.3 years.
- **The coexistence check is not a projection.** Conditions are held at
  their 2001-2010 averages. A few stocks are still changing slowly in 2100
  in the simulations with seals held at 1961 (up to 12% over the last 20
  years).

## References

- Adekoya, E.O., Tittensor, D.P., Boyce, D.G., Fulton, E.A. & Blanchard, J.L.
  (2026) Re-examining top-down forcing on the Eastern Scotian Shelf fish
  community using a multispecies size spectrum model. ICES J. Mar. Sci.
  83(10): fsag195. doi:10.1093/icesjms/fsag195
- Benoit et al. (2011), cited through Neuenhoff et al. (2019) and Rossi et al.
  (2024) for the 2 t a year. Not looked up.
- Bowen, W.D. & Harrison, G.D. (1994) Offshore diet of grey seals
  *Halichoerus grypus* near Sable Island, Canada. Mar. Ecol. Prog. Ser. 112:
  1-11.
- Bowen, W.D. & Harrison, G. (2007) Seasonal and interannual variability in
  grey seal diets on Sable Island, eastern Scotian Shelf. NAMMCO Sci. Publ.
  6: 123-134. doi:10.7557/3.2728
- Bowen, W.D., Lawson, J.W. & Beck, B. (1993) Seasonal and geographic
  variation in the species composition and size of prey consumed by grey
  seals (*Halichoerus grypus*) on the Scotian Shelf. Can. J. Fish. Aquat.
  Sci. 50: 1768-1778. doi:10.1139/f93-198
- Bundy, A. (2004) Mass balance models of the eastern Scotian Shelf before
  and after the cod collapse and other ecosystem changes. Can. Tech. Rep.
  Fish. Aquat. Sci. 2520.
- Bundy, A. (2005) Structure and functioning of the eastern Scotian Shelf
  ecosystem before and after the collapse of groundfish stocks in the early
  1990s. Can. J. Fish. Aquat. Sci. 62: 1453-1473. doi:10.1139/f05-085
- DFO (2006) Recovery potential assessment for winter skate on the eastern
  Scotian Shelf (NAFO Division 4VW). DFO Can. Sci. Advis. Sec. Sci. Advis.
  Rep. 2005/062.
- den Heyer, C.E., Bowen, W.D. & McMillan, J.I. (2014) Long-term changes in
  grey seal vital rates at Sable Island estimated from POPAN mark-resighting
  analysis of branded seals. DFO Can. Sci. Advis. Sec. Res. Doc. 2013/021.
- den Heyer, C.E. & Bowen, W.D. (2017) Estimating changes in vital rates of
  Sable Island grey seals using mark-recapture analysis. DFO Can. Sci. Advis.
  Sec. Res. Doc. 2017/054.
- Gallon, S. (2008) Foraging strategies in grey seals (*Halichoerus grypus*):
  foraging effort and prey selection. PhD thesis, University of St Andrews,
  Scotland, UK. Cited through Smout et al. (2014).
- Hammill, M.O., den Heyer, C.E., Bowen, W.D. & Lang, S.L.C. (2017) Grey seal
  population trends in Canadian waters, 1960-2016 and harvest advice. DFO
  Can. Sci. Advis. Sec. Res. Doc. 2017/052.
- Mohn, R. & Bowen, W.D. (1996) Grey seal predation on the eastern Scotian
  Shelf: modelling the impact on Atlantic cod. Can. J. Fish. Aquat. Sci. 53:
  2722-2738. doi:10.1139/f96-239
- Nelson, G.A. & Ross, M.R. (1991) Biology and population changes of northern
  sand lance (*Ammodytes dubius*) from the Gulf of Maine to the Middle
  Atlantic Bight. J. Northw. Atl. Fish. Sci. 11: 11-27. doi:10.2960/J.v11.a2
- Neuenhoff, R.D., Swain, D.P., Cox, S.P., McAllister, M.K., Trites, A.W.,
  Walters, C.J. & Hammill, M.O. (2019) Continued decline of a collapsed
  population of Atlantic cod (*Gadus morhua*) due to predation-driven Allee
  effects. Can. J. Fish. Aquat. Sci. 76: 168-184. doi:10.1139/cjfas-2017-0190
- O'Boyle, R. & Sinclair, M. (2012) Seal-cod interactions on the Eastern
  Scotian Shelf: reconsideration of modelling assumptions. Fish. Res.
  115-116: 1-13. doi:10.1016/j.fishres.2011.10.006
- Ortega-Cisneros, K., Fierros-Arcos, D., Lindmark, M., et al. (2025) An
  integrated global-to-regional scale workflow for simulating climate change
  impacts on marine ecosystems. Earth's Future 13: e2024EF004826.
  doi:10.1029/2024EF004826
- Rossi, S.P., Wang, Y., den Heyer, C.E. & Benoit, H.P. (2024) Evaluating the
  potential impacts of grey seal predation and fishery bycatch/discards on
  cod productivity on the Western Scotian Shelf and in the Bay of Fundy.
  ICES J. Mar. Sci. 81: 944-960. doi:10.1093/icesjms/fsae053
- Simon, J.E. & Frank, K.T. (1995) An assessment of the skate fishery in
  Division 4VsW. DFO Atl. Fish. Res. Doc. 95/71.
- Smout, S., Rindorf, A., Hammond, P.S., Harwood, J. & Matthiopoulos, J.
  (2014) Modelling prey consumption and switching by UK grey seals. ICES J.
  Mar. Sci. 71: 81-89. doi:10.1093/icesjms/fst109
- Sparling, C.E. & Fedak, M.A. (2004) Metabolic rates of captive grey seals
  during voluntary diving. J. Exp. Biol. 207: 1615-1624.
  doi:10.1242/jeb.00952
- Swain, D.P., Jonsen, I.D. & Myers, R.A. (2006) Recovery potential
  assessment of 4T and 4VW winter skate (*Leucoraja ocellata*): population
  models. DFO Can. Sci. Advis. Sec. Res. Doc. 2006/004.
- Trzcinski, M.K., Mohn, R. & Bowen, W.D. (2006) Continued decline of an
  Atlantic cod population: how important is gray seal predation? Ecol. Appl.
  16: 2276-2292. Cited through Hammill et al. (2017).

## Pick up this model

For someone taking the model on. You do not need to redo the calibration.

### Get it

- Take the whole `FishMIP3a_ESS_mizer/` folder. The parameters alone will
  not run: the model's additions to mizer are in `R/`, and they must be
  sourced before the model is loaded.
- Install the package versions in `renv.lock` (R 4.5, mizer 3.4,
  therMizer 1.1).
- The raw GFDL files outside the folder are needed only to rebuild the
  forcing (steps 00a and 00b).

### Load and run

From the top folder of the repository (about two minutes):

```bash
Rscript FishMIP3a_ESS_mizer/load_and_run.R
```

It loads the calibrated model, runs the historical simulation and prints
numbers to check against: cod 1,090, 551 and 99 kt in 1961, 1985 and 2010,
and 174 thousand seals eating 306 kt of fish in 2010.

### Run with `run_model()`, not `project()`

Three things happen in `R/run_model.R`, outside the parameters. A plain
`project()` leaves them out.

- Seal numbers are set from the observed counts at the start of every year.
- Cod, haddock, pollock and redfish change catchability from 1993.
- The skates are fished at a fixed rate in 1994-2004.

### Run past 2010

The model is calibrated once, to 1978-1981. A longer run needs forcing for
the extra years, not a new calibration. Give the temperature and plankton
for the years after 2010:

```r
setup <- build_run_setup(temperature_after_2010 = temperature,   # years in rows, two depth layers
                         plankton_after_2010 = plankton)         # years in rows, resource size classes
run <- run_model(setup, fished = TRUE, seals = "counts", pre_run_passes = 1,
                 seal_preference_factors = seal_preference_factors)
```

- The run goes to the last year given. The years to 2010 are unchanged.
- The two matrices have the layout of the files in `forcing/`, with the
  years as row names.
- Effort after 2010 is held at its 2001-2010 average. To use other effort,
  change the rows of `setup$effort_by_year` before running.
- Seals after the last count (2021) stay at the average of the last eight
  counts.
- No forcing beyond 2010 comes with this folder. The series to 2100 in
  `Ess_Fishmip_data/` joins GFDL-ESM4 SSP5-8.5 to the 3a series on single
  years (2010 and 2015), and 2010 was a warm year. Rebuild that join before
  using it.

### Change something

- Every number is in `settings.R`, with its source.
- A change takes effect from the step that reads it. Rerun from that step
  to step 08.
- New forcing, effort or seal counts need no step rerun: they are read when
  the model is run.

### Check your set-up

- Run the steps from a clean checkout. The scores should be 0.283 and 0.354
  (1970-2004) and 0.402 and 0.692 (2005-2010).
- Run `tests/check_coexistence_to_2100.R`. It should pass.
- After a rerun git shows no file as changed except
  `output/calibrated_model.rds`. That file holds the time it was made; its
  contents are the same.

### Know the weak points

Read "Assumptions" and "Additional notes" above. The ones that matter most
for new work:

- **Sand lance** is set at 6,000 kt, four fifths of the fish biomass. It is
  assumed.
- **The seal effect on skates** is set so the skates persist, at a seventh
  of what the winter skate assessment implies.
- **Thorny skate's thermal limit** (5.0 °C) is passed in 2000 and 2009. With
  temperature held at its 1961-1970 mean, thorny skate is 45% higher in
  2001-2010. In a warmer run this limit, and those of the hakes, redfish and
  halibut (7.8 to 7.9 °C), will decide the result.
- **Monkfish** ends 17 times its survey.
- **Climate has little effect over 1961-2010.** With temperature and plankton
  held constant, 16 of 19 species change by 4% or less. Fishing and seals
  drive the model.

### Avoid these traps

- **Thermal limits.** Editing `temp_min` or `temp_max` in the species
  parameters of a built model does not change the limits therMizer uses.
  Check the stored values after any change.
- **Paths.** Every script runs from the top folder of the repository.
- **Seal biomass in 2010.** In `output/four_runs.rds` the seal's own biomass
  for 2010 is about 5% off, because that year is saved before the seals are
  set to the count. Seal numbers, fish eaten and all fish values are right.
