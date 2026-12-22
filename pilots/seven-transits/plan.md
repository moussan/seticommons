# Local plan for a seven-object timing test

This exploratory plan precedes the sample queries and timing analysis. Archive metadata and sample rows were inspected to determine column names and availability. The first two hundred KOI numbers have been used in a previous experiment on transit depths. This is a different question using transit times. Request only KOI numbers below 200. Leave the earlier study's higher-numbered test set untouched. For a future independent test, use new host stars outside the original Kepler field, such as TESS targets, with independent stellar densities.

## Physical prediction

Seven small screens of identical projected cross section share a circular orbit of period 7p at almost equal angular intervals. Small maintained offsets in mean longitude set the successive timing residuals proportional to the cyclic word [0,1,1,-1,1,-1,-1]. Fit a sign and phase, corresponding to time reversal and arbitrary starting position. In the short-chord limit a single-object fit at period p infers about 1/7 of the independently estimated stellar density. The geometric prediction and the specific repeating timing pattern must both hold.

## Selection

Join the NASA cumulative KOI table with Holczer et al. Table 3 by KOI number. Require candidate or confirmed status, LS, MCMC or LS+MCMC, positive measured stellar mass, radius, transit density and duration, fitted impact parameter from 0 to 0.8, 0 < radius ratio < 0.15, and duration < 10% of the period. Estimate geometric multiplicity as 1.408 times the stellar mass in solar units divided by the cubed stellar radius in solar units and transit density in g/cm³. Flag the interval [7/1.5, 7×1.5], an exploratory window for imprecise catalog estimates. Run the same timing test on other eligible hosts as controls. No other ring order will be tried.

Use the published event number N. Discard duplicate (KOI,N) pairs, overlapping events, flagged or nonfinite O−C timings and nonpositive or nonfinite errors. Require a matching period from the timing ephemeris within 0.1%. Keep groups floor(N/7) with at least five valid events. Require at least eight groups. For each host prefer an eligible geometric match then the lowest eligible KOI. Keep the list of geometric matches that fail timing coverage.

## Prediction and validation

Remove a separate weighted linear trend within each group from both timing and trial signal. Use inverse reported variance weights. Train on the earliest floor(B/2) of B retained groups. Choose the circular shift with greatest weighted chi-square improvement and fit one signed amplitude. Freeze both. Use validation improvement over the trend-only model as the score. Compare to three frozen sinusoidal alternatives at harmonics 1, 2, 3 of the seven-event cycle with both quadratures fit on the same training groups.

Generate 19,999 randomizations by independently rotating the predicted seven phases in each late group, preserving its actual observations, masks, weights and fitted training amplitude. Use a one-sided plus-one tail. This conditional reference assumes exchangeable cycle phases. It cannot distinguish a signal from a coherent sampling artefact. For a lead require a density match, positive improvement exceeding each sinusoid, and p-value times the total number of tested hosts at most 0.05. Inspect cadence proximity and require independent follow-up for any lead. No inference of technology.

## Sensitivity

Inject the same timing word into real data at 1, 5 and 10 minutes, both signs and all seven starting phases. Rerun the training and validation. Report timing recovery separately from density eligibility. Do not infer survey completeness or the frequency of civilizations. Additional diagnostics will be labeled exploratory.
