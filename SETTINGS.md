# Settings, frozen before the test years

Everything here was chosen on Swarm A, 2014 to 2019. No orbit from 2020 to 2026 had been predicted or plotted, apart from Swarm A in April and May 2024 (see [RULES.md](RULES.md)). The numbers are in [settings.json](settings.json), and `score.py` counts with them as they are.

## The rules

| | Size of the density error | Fades with a time constant of | Everything that isn't drag, after 24 h |
|---|---|---|---|
| Published | 15% | 11.6 days | none |
| Fitted | 19.3% | 1.2 days | 0 m |
| Storm-aware | 13.9%, plus 59.5% per 100 units of storm level | 1.8 days | 6 m |

They come from 2,085 predictions with 72 hours free of burns. The misses after 24, 48 and 72 hours are used together, with the covariance each rule gives them. Set on 2014 to 2016 alone, the storm-aware rule gets 11.4% plus 51.7%, and on 2017 to 2019 alone 14.8% plus 80.4%.

The storm level is the mean ap of the last 24 hours for the fitted day. For each predicted day it is the larger of that and NOAA's predicted Ap.

## Choices the rules left open

- **Late or broken NOAA reports.** A report counts only if it was issued on its own day. Reports with gaps, or with one table typed into the other, are skipped, and the last good one is used. That happens for 24 of the 2,135 predictions.
- **Missing F10.7.** The last value is carried on. There is one such day in 2014 to 2019.
- **81-day mean of F10.7.** It always ends the day before the start, for all three kinds of space weather.
- **Burns.** A minute counts as a burn if the velocity changes by more than 0.3 mm/s along the track, 0.5 radial or 1.0 across, beyond what the orbit model gives. On days without a burn the largest changes are 0.13, 0.29 and 0.30. This finds 29 days in six years ([list](results/burns_A_2014_2019.txt)).

## Checks

- The orbit model follows quiet days to about 1 m in every year from 2014 to 2019, with one drag factor per revolution ([numbers](results/quiet_days_A.txt)).
- Made-up density errors of a known size, flown through the real orbit code on 400 days: after 24 hours 94.3% are inside the 95% range with the same size every day, and 95.5% with a size that grows in storms. The counting error is 1.1 points ([numbers](results/made_up_errors.txt)).

## Known before the test

- In their own years the fitted and the storm-aware rule are slightly too wide after 24 hours ([table](results/score_A_2014_2019.txt)).
- NOAA's forecast gives larger misses on quiet days than simply carrying yesterday on (73 m against 48 m in the median), because it predicts more activity than comes.
- On 13 and 14 May 2014 the drag more than doubles for two blocks of about nine hours, always at the same part of the orbit and with a quiet storm index. That looks like the satellite was turned on purpose. The rules only leave out burns and gaps, so those days are still in.
- F10.7 values raised by a flare (such as 22 June 2015) are used as published.
