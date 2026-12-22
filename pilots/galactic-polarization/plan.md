# Local plan for a polarized pilot carrier

Written after surveying the literature, table structure and calibration notes, before extracting the selected spectral-window values. This is exploratory. Keep the Sgr A* 11 April 2017 numerical rows out of the calculation and out of the input file. They share the campaign and some systematics, so fresh data will still be needed. Use only 6 and 7 April. Do not open other targets for a control.

Hypothesis. A transmitter unresolved against the Galactic Centre supplies a steady, broadband, 100% linearly polarized reference with flat *received* flux density and a fixed received polarization angle across the retained ALMA windows. Use Goddi et al. (arXiv 2105.02272v1) Table 10, I,Q,U in mJy. Drop the third spectral window at 227 GHz on both days because the table flags absorption. Use the quoted errors. The test is of the averages only.

Test 1.50 Jy and 0.50 Jy. Find the largest flux possible at any one common polarization direction while the residual has linear polarization at most its intensity. Repeat with a conditional 20% cap on the background. Check a free direction per frequency common across dates, then fully free directions. Account for arbitrary orientation and possible rotation. Use a second solver and quantify the gap. Stress with a favourable 10% gain, two quoted errors on intensity, 1% extra intensity, a Q,U error disk of twice the quadrature sum plus 30% of the linear amplitude. Also check 80% received polarization. No probability coverage is implied.

Measure false exclusion under synthetic physical background, calibration and noise. Verify against known mixtures, show how a naive net polarization limit fails and distinguish evidence for a signal from mere feasibility. Label post-plan additions.
