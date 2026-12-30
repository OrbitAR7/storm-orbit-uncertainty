# storm-orbit-uncertainty

A predicted orbit comes with an uncertainty. This repository asks whether that uncertainty stays true in a solar storm. I check it on ESA's Swarm satellites, because their real orbits are known to a few centimetres.

The study is in progress. [RULES.md](RULES.md) was written before the data for the full study was downloaded. The uncertainty is set on Swarm A from 2014 to 2019 and frozen in [SETTINGS.md](SETTINGS.md). The test on Swarm A and B from 2020 to 2026 comes next.

## Done so far: a small test

Swarm A, April and May 2024, with the big storm of 10 to 12 May. Every 12 hours I fit the orbit to the last 24 hours, carry it 24 hours ahead and compare it with the real orbit.

![Miss along the orbit after 24 hours for each prediction in April and May 2024](results/first_test.png)

| | Result |
|---|---|
| Fit to a quiet day, one drag factor per revolution (median) | 1.0 m |
| Miss along the orbit after 24 hours, quiet days (median) | 193 m |
| The same with the space weather that really came | 166 m |
| Prediction from 10 May, 12:00 | 4.4 km |
| Largest miss | 10.7 km |

Even with the real space weather, the prediction from 10 May misses by 2.4 km. So a better storm forecast would remove only part of the error, and most of the rest comes from the atmosphere model. All numbers are in [first_test.txt](results/first_test.txt).

"Known at the start" here means that the last day's space weather is simply carried on. The full study uses the forecasts NOAA really issued.

## Orbit model

Gravity to degree and order 60, Sun and Moon, solid Earth tide, relativity, sunlight on a sphere, and drag with NRLMSIS 2.1 in air that turns with the Earth. Drag has one fitted factor. Steps of 60 seconds with an order-8 Runge-Kutta method.

## Run it

```bash
pip install -r requirements.txt
python get_data.py small
python -m first_test.check_model
python -m first_test.predict
python -m first_test.summary
python -m first_test.plot
```

The prediction step takes about four minutes on eight cores. The monthly gravity field (`GSM-2_2024122-2024152_GRFO_UTCSR_BA01_0603.gz`, GRACE-FO, CSR release 6.3) comes from NASA PO.DAAC, needs a free Earthdata login and goes in `data/gravity`.

The full study needs about 4.1 GB of orbits. For each satellite and span of years (here Swarm A, 2014 to 2019):

```bash
python get_data.py full
python prepare.py A 2014 2019
python jumps.py A 2014 2019
python burns.py A 2014 2019
python predict.py A 2014 2019
python set_rules.py
python score.py A 2014 2019
```

`predict.py` takes about half an hour for these six years on eight cores. `made_up_errors.py` and `quiet_days.py` are the two checks described in the rules.

`python -m pytest` checks the gravity code, the rotation matrices, the leap seconds and the filling of missing values.

## Data

- [Swarm precise orbits](https://swarm-diss.eo.esa.int/), ESA
- [ap index and F10.7](https://kp.gfz.de/en/data), GFZ
- [Daily space weather reports](ftp://ftp.swpc.noaa.gov/pub/warehouse/), NOAA SWPC
- GRACE-FO monthly gravity field, UT Austin CSR, from PO.DAAC

## Related work

- F. Schiemenz, *Covariance and Uncertainty Realism for Low Earth Orbiting Satellites via Quantification of Dominant Force Model Uncertainties*, thesis, University of Würzburg, 2021. The formula for how a density error grows into an orbit error. Checked there with simulations.
- S. J. Setty, [*Orbit and Uncertainty Propagation for Space Object Catalogue Maintenance*](https://elib.dlr.de/140658/), thesis, Universität der Bundeswehr München, 2020. Checks a drag uncertainty against the precise orbits of five satellites in 2016.
- Mosiężny et al., [*Storm-proofing LEO Cataloguing*](https://amostech.com/TechnicalPapers/2026/Poster/Mosiezny.pdf), AMOS 2026. 22 satellites and 19 quiet and disturbed periods, with several ways to correct the uncertainty. The authors ask for a test on satellites and storms the method hasn't seen, and that is what this study tries to add.
