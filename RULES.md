# Rules of the study

Written on 30 December 2026, before the Swarm orbits for the full study were downloaded.

One thing I had already seen: Swarm A in April and May 2024, from the small test in this repository. Those two months fall in the test years, so the main numbers are given with and without them.

## Question

A predicted orbit comes with an uncertainty. In low orbit most of it comes from the air, and the air changes in a solar storm.
If I set the uncertainty on past years and then leave it alone, is it still true in later years, on another satellite, and in storms?

## Data

- Precise orbits of Swarm A and Swarm B from ESA, January 2014 to October 2026. I take them as the truth.
- The storm index ap and the solar flux F10.7 from GFZ.
- The forecasts NOAA issued every day at 22:00 UTC (predicted Ap and F10.7 for the next three days).

Settings may be chosen on **Swarm A, 2014 to 2019**. The test is **Swarm A and Swarm B, 2020 to 2026**. Nothing from the test years is predicted or plotted before the settings are frozen in a file in this repository.

The first group has 46 days with ap of 80 or more, the second has 79, and the second has the stronger storms (22 days against 7 with ap of 154 or more). So the rule has to hold in storms stronger than most it was set on.

## Predictions

- One prediction a day per satellite, starting at 00:00 UTC, two hours after NOAA's report.
- Position, velocity and one drag factor are fitted to the 24 hours before the start. The orbit is then carried 72 hours ahead. The main result is the miss along the orbit after 24 hours. The misses after 48 and 72 hours are given too.
- Every prediction is made three times with different space weather after the start: NOAA's forecast (the main one), yesterday carried on, and what really came. The fit is the same for all three and uses only what was known at the start.
- The orbit model is the one from the small test.

## Uncertainty rules to compare

All three describe the error of the atmosphere model as a share of the density that fades with time.

1. **Published.** The formula of Schiemenz (2021) with a 15% error and a fading rate of 1e-6 per second. Not tuned.
2. **Fitted.** The same idea, worked through the 24-hour fit, because the fitted drag factor already takes out part of the error. The size of the error, the fading rate and a small constant part for everything that isn't drag are set by maximum likelihood on the first group.
3. **Storm-aware.** Like the second, but the size grows with the storm level known at the start: the larger of NOAA's predicted Ap and the mean ap of the last 24 hours. One more number to set.

## What counts as true

- Main measure: how often the real satellite is inside the 95% range. Also the 68% range, and the mean squared miss in units of the predicted uncertainty, which should be 1.
- The spread of these numbers comes from resampling blocks of 27 days (one turn of the Sun). Both satellites stay together in a block, because they feel the same storms.
- A rule is "too narrow" if even the upper end of its 95% interval is below 95%, and "too wide" if even the lower end is above. Otherwise the test found no difference, which isn't proof that the rule is right.

Two ways to sort the predictions, and they answer different questions:

- **By what was known at the start** (storm level under 15, 15 to 30, 30 and over). A good uncertainty should be true in each of these groups. This is the main table.
- **By what then happened** (highest ap in the predicted day: up to 15, up to 67, 80 and over). No honest forecast can be right 95% of the time among the days that turned out worst, so this table only shows how bad a surprise gets.

## Burns

Swarm fires its thrusters now and then, and one small burn can move the satellite by kilometres in a day.
Burns are found from the precise orbit alone, as a sudden jump in its energy, and never from the size of a prediction miss. The finder is set on the first group. Any prediction with a burn or a data gap in its fit or its predicted days is left out, and all of them are listed.

## Checks before the settings are frozen

- The orbit model must still follow quiet days in the years with little sunspot activity, when drag is weak and other small forces show.
- With made-up density errors of a known size, the second and third rule must reach 95% within the counting error.

## Afterwards

The settings aren't changed after the test years are opened. If a rule fails, the result stands. The three kinds of space weather then show how much of the miss came from the storm forecast and how much from the atmosphere model. Anything tried after that is marked as tried afterwards.
