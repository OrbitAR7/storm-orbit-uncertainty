# storm-orbit-uncertainty

A predicted orbit comes with an uncertainty. This repository asks whether that uncertainty is still true in a solar storm, on years and a satellite it was never set on. I check it on ESA's Swarm satellites, because their real orbits are known to a few centimetres.

The rules were written before the data was downloaded ([RULES.md](RULES.md)). The settings come from Swarm A, 2014 to 2019, and were frozen ([SETTINGS.md](SETTINGS.md)) before any orbit from the test years was predicted, apart from two months seen in a small first test. The test is Swarm A and B, 2020 to 2026, counted once.

## Result

![Share of predictions inside the 95% range for three rules, on calm, unsettled and stormy days](results/inside_95.png)

How often the real satellite was inside the 95% range, 24 hours ahead. The brackets are 95% intervals.

| Storm level known at the start | Predictions | Published rule | Fitted rule | Storm-aware rule |
|---|---|---|---|---|
| Calm (under 15) | 3,129 | 97.2% (96.3 to 98.1) | 99.1% (98.5 to 99.6) | 98.2% (97.5 to 98.9) |
| Unsettled (15 to 30) | 1,277 | 95.5% (93.8 to 97.1) | 98.3% (97.1 to 99.3) | 98.8% (97.8 to 99.6) |
| Stormy (30 and over) | 369 | 80.5% (74.6 to 85.8) | 88.1% (83.0 to 92.5) | 95.4% (92.1 to 98.1) |

- **On stormy days only the storm-aware rule held.** It is the one that grows with the storm level known at the start. On Swarm B alone, which no setting came from, it gets 94.7%. Without April and May 2024, the two months I had already seen for Swarm A, it gets 95.8%.
- **On all other days it is too wide.** It holds 98% to 99% there, so the orbit is known better than it says.
- **The shape isn't right either.** On stormy days its 68% range holds 85%. Most misses are small and a few are very large, which a normal distribution doesn't describe.
- **It pays with width.** On stormy days its range is about twice as wide as the published one. A score that rewards narrow ranges (CRPS) finds no real difference between the three. The log likelihood, which punishes a miss far outside the range, clearly prefers it.
- **The strongest storms are still a problem.** With a storm level of 80 or more it holds 24 of 28. The four outside are two storms, 11 May 2024 and 20 January 2026, on both satellites.

All tables, also for 48 and 72 hours, are in [score_AB_2020_2026.txt](results/score_AB_2020_2026.txt).

![Real miss of Swarm B from April to June 2024 with the 95% limits of two rules](results/may_2024.png)

## Where the misses come from

I worked this out after the test. It doesn't change the settings or the result.

- **One-day spikes in the solar flux.** On 13 days in the test years the F10.7 value jumps for a single day. For six of them NOAA's report names a strong flare between 16:00 and 21:00 UTC, close to the time F10.7 is measured. The atmosphere model takes such a value as a hotter atmosphere. Only 50 of the 4,775 predictions use one, but they give 20 of the 87 misses outside the storm-aware range. With the spike smoothed out, 1 of the 50 is outside and the median miss drops from 971 m to 270 m ([numbers](results/flux_spikes.txt)).
- **The Sun's activity.** The rules treat the density error as a fixed share of the density. That share is smaller when the Sun is active, and most of the test years are. It is the main reason the range is too wide, and it already shows in the years the settings came from ([numbers](results/explain_2020_2026.txt)).
- **The atmosphere model in a storm.** On days with ap of 80 or more, the space weather that really came would have removed only 30% of the squared miss. Most of the rest is the model.
- **The satellite.** On 18 December 2020 the drag on Swarm A almost doubles for one day and on Swarm B it doesn't change. That looks like Swarm A was turned.

## What it doesn't show

There are 191 separate stormy days, two satellites at similar heights and one atmosphere model. "No difference found" on stormy days isn't proof that the rule is right. The next version should use the Sun's activity and catch flux spikes on the day itself, and it needs new data to be tested on, because these years have now been seen.

## How it works

Every day at 00:00 UTC I fit position, velocity and one drag factor to the last 24 hours, carry the orbit 72 hours ahead with the space weather forecast NOAA had issued two hours before, and compare it with the real orbit. Predictions with a thruster burn or a data gap are left out and listed (Swarm A [2014 to 2019](results/left_out_A_2014_2019.txt) and [2020 to 2026](results/left_out_A_2020_2026.txt), Swarm B [2020 to 2026](results/left_out_B_2020_2026.txt)).

The three rules describe the error of the atmosphere model as a share of the density that fades with time:

- **Published:** the formula of Schiemenz (2021) with a 15% error, not tuned.
- **Fitted:** the same idea worked through the 24-hour fit, with the size and the fading set on the first group of years.
- **Storm-aware:** like the fitted one, but the size grows with the storm level known at the start.

The orbit model has gravity to degree and order 60, Sun and Moon, solid Earth tide, relativity, sunlight on a sphere, and drag with NRLMSIS 2.1 in air that turns with the Earth. Steps of 60 seconds with an order-8 Runge-Kutta method. It follows quiet days to about 1 m with one drag factor per revolution.

## The small test before

Swarm A, April and May 2024, a prediction every 12 hours. The median miss after 24 hours was 193 m on quiet days, and the largest in the storm was 10.7 km. It was only meant to show that the orbit model is good enough ([plot](results/first_test.png), [numbers](results/first_test.txt)).

## Run it

```bash
pip install -r requirements.txt
python get_data.py full
```

This needs about 4.1 GB of orbits. The monthly gravity field (`GSM-2_2024122-2024152_GRFO_UTCSR_BA01_0603.gz`, GRACE-FO, CSR release 6.3) comes from NASA PO.DAAC, needs a free Earthdata login and goes in `data/gravity`.

For `A 2014 2019`, `A 2020 2026` and `B 2020 2026`:

```bash
python prepare.py A 2014 2019
python jumps.py A 2014 2019
python burns.py A 2014 2019
python predict.py A 2014 2019
python left_out.py A 2014 2019
```

`set_rules.py` made `settings.json` from the first group. Then the test, the plots and the two scripts that look for the causes:

```bash
python score.py AB 2020 2026
python plot.py
python explain.py
python flux_spikes.py AB 2020 2026
```

`predict.py` takes about half an hour for each group on eight cores. `made_up_errors.py` and `quiet_days.py` are the checks made before the settings were frozen. The small test runs with `python get_data.py small` and the scripts in `first_test`. `python -m pytest` checks the gravity code, the rotation matrices, the leap seconds and the filling of missing values.

## Data

- [Swarm precise orbits](https://swarm-diss.eo.esa.int/), ESA
- [ap index and F10.7](https://kp.gfz.de/en/data), GFZ
- [Daily space weather reports](ftp://ftp.swpc.noaa.gov/pub/warehouse/), NOAA SWPC
- GRACE-FO monthly gravity field, UT Austin CSR, from PO.DAAC

## Related work

- F. Schiemenz, *Covariance and Uncertainty Realism for Low Earth Orbiting Satellites via Quantification of Dominant Force Model Uncertainties*, thesis, University of Würzburg, 2021. The formula for how a density error grows into an orbit error. Checked there with simulations.
- S. J. Setty, [*Orbit and Uncertainty Propagation for Space Object Catalogue Maintenance*](https://elib.dlr.de/140658/), thesis, Universität der Bundeswehr München, 2020. Checks a drag uncertainty against the precise orbits of five satellites in 2016.
- Mosiężny et al., [*Storm-proofing LEO Cataloguing*](https://amostech.com/TechnicalPapers/2026/Poster/Mosiezny.pdf), AMOS 2026. 22 satellites and 19 quiet and disturbed periods, with several ways to correct the uncertainty. The authors ask for a test on satellites and storms the method hasn't seen, and that is what this study tries to add.
