# Kriging the Helene water surface: the concepts

*This note explains the idea behind `Helene_WSE_Kriging_v5.py`. The numbers in sections 2 to 4 are an example from an early French Broad run. The results in section 5 are those of version 5.2.*

## 1. The problem

High-water marks (HWMs) give the Helene peak water surface at a few hundred points. The map needs that surface continuously along every stream. Kriging is the interpolator for this job. It weighs each mark by how much, *statistically*, the marks at that distance tell us about each other. It also reports how uncertain every estimate is. Simpler interpolators, such as inverse distance or splines, give neither.

## 2. Trend first, then krige what is left

Kriging assumes the quantity being interpolated is **stationary**. Two values a distance *h* apart should differ, on average, by an amount that depends only on *h*, not on where along the river they sit. The raw water-surface elevation (WSE) is nowhere near stationary:

* **The river falls.** Elevation drops hundreds to thousands of feet from the headwaters to the mouth. Two points 1,000 ft apart differ by mostly *slope*, and slope changes along the river.
* **The river grows.** Discharge, and with it flow depth, rises with drainage area. This follows the familiar power-law (log-linear) relation, Q ∝ A^b. Depth jumps at every confluence.
* **Structures make steps.** Bridges and culverts put local steps in the profile.

So the method never kriges elevation. It splits the surface into a known **trend** and a **residual**:

> Helene WSE(s) = FIS 1% WSE(s) + r(s)

The trend is the effective FIS **1%-annual-chance profile**, a HEC-RAS model. That model already contains all three effects above:
* the bed slope, so elevation falls downstream;
* discharges that step up at each flow-change point, from drainage-area regressions, so 1% depth grows downstream as watershed area grows;
* the hydraulic steps at modelled structures.

Only the residual r(s) is kriged. r(s) is how far Helene stood above or below the 1% surface. Once the trend is removed, the residual is a much better candidate for stationarity. On this basin it varies by a few feet, where the raw WSE varies by thousands.

**What the trend does *not* capture.** Helene was not a uniformly scaled-up 1% event. If its excess over the 1% depth also grows with drainage area (bigger rivers running further above their 1% level, say), the residual has a residual trend of its own. The method handles this only *locally*:
* each prediction uses its 15 nearest HWMs along the same stream;
* *ordinary* kriging estimates a local mean from those HWMs instead of assuming one global mean.

A slow drift along a river is therefore followed. A systematic difference *between* small and large streams is not modelled explicitly (see section 6).

## 3. The variogram: how similarity decays with distance

The **semivariance** at separation *h* is half the expected squared difference between residuals that far apart along the stream:

> γ(h) = ½ · E[ (r(s + h) − r(s))² ]

It measures how *dissimilar* two marks are at that distance. Close marks have similar residuals (small γ); distant ones differ more (large γ).

**Lag and binning.** Every pair of HWMs on the same flow path gives one point: its separation *h* (the **lag**, measured along the stream) and its squared difference. There are 29,357 such pairs within 5,000 ft of each other on this basin. The pairs are grouped into lag bins, and each bin gives one value of the **empirical variogram**. The method uses the robust Cressie–Hawkins estimator, so a few bad marks cannot dominate a bin. Pairs from different streams are never mixed: distance across a ridge means nothing hydraulically.

**Fit range (`max_lag`).** Only pairs closer than 5,000 ft are used for the fit. Kriging uses nearby marks, so the variogram only needs to be right at short lags. Very long lags mostly measure along-river drift, not local structure.

**The model.** A smooth curve is fitted through the bins:

> γ(h) = c₀ + b·h^a   (fitted: 0.300 + 0.0301·h^0.60, in ft², h in ft)

* **c₀ = 0.30 ft², the nugget.** This is the jump at zero distance: dissimilarity that no amount of closeness removes. It is the sum of two parts:

  | Part | ft² | What it is |
  |---|---|---|
  | Measurement error (average) | 0.20 | each HWM's survey uncertainty, from its quality rating |
  | Microscale variation | 0.10 | real differences between marks a few feet apart: debris line against mud line, outside against inside of a bend, mark against a building wall |
  | **Nugget c₀** | **0.30** | |

  The microscale part is chosen by cross-validation (section 5), not by eye. The 0.20 average is used only to draw one curve. In the kriging itself, each HWM carries its *own* error variance plus the shared 0.10 ft².
* **b·h^a, the growth.** Dissimilarity keeps rising with distance, more slowly than linearly (a = 0.60). It has no plateau (*sill*). That fits a river: residuals far apart along the stream are never fully independent, but they keep diverging.

## 4. Kriging: the best weights, and their uncertainty

At any station s₀, the residual is estimated as a weighted sum of the nearby HWM residuals:

> r̂(s₀) = Σ λᵢ · rᵢ   with Σ λᵢ = 1

The weights are chosen to **minimise the expected squared error** of that estimate, given the variogram. The constraint that the weights sum to 1 keeps the estimate unbiased whatever the local mean is; this is *ordinary* kriging. Solving that small linear system has three consequences:

* **Distance matters through the variogram, not a fixed formula.** A mark 50 ft away gets far more weight than one 2,000 ft away, by exactly the amount the variogram supports.
* **Clustered marks share weight.** Five marks at one bridge do not outvote one mark half a mile away five to one.
* **Error is honoured, not forced.** Each mark's own error variance is part of the system, so the surface passes *near* a Poor mark but does not chase it. Excellent marks pull harder.

The same equations give the **kriging variance**, and its square root is the SD map. The SD is small near marks and grows with distance from them:

| Distance from a single 'Good' HWM | 0 ft | 100 ft | 500 ft | 1,000 ft | 2,000 ft |
|---|---|---|---|---|---|
| Kriging SD of the WSE | 0.1 ft | 1.1 ft | 1.7 ft | **2.0 ft** | 2.4 ft |

The main product maps only where SD ≤ 2.0 ft. That reaches about 1,000 ft beyond the last mark of a cluster, and bridges gaps of up to about 4,500 ft between two marks. Gaps wider than that are blank in the main product, but filled in the LowConfidence tier. Far from all marks, the estimate relaxes toward the local mean of the nearest marks, and the SD says how little that is worth.

## 5. Checking it

**Leave-one-out.** Each HWM is removed in turn and predicted from the others. The **error** shows accuracy. The **z-score**, error ÷ predicted SD, shows whether the SD is honest: about 95% of z should fall within ±1.96. In version 5.2 the RMSE is 0.64 m, the median absolute error is 0.28 m, and 91% of the marks fall inside the predicted 95% range. This test was also used to choose settings, so it is not independent.

**Hold-out.** A fifth of the marks is withheld at a time, in groups of neighbors, and the variograms are fitted again without them (`release_v52/holdout_test.py`). The RMSE is 0.75 m, and 89% of the withheld marks fall inside the predicted 95% range. The stated uncertainty is therefore slightly too small.

**Stream gauges.** Gauges are not used to make the maps. At 22 gauges the map differs from the recorded crest by a median of -0.05 m, with an RMSE of 0.57 m.

Marks with |z| > 3 are flagged as outliers. The code does not remove them; a person decides, and the decisions file records it ([`Review_Decisions.md`](Review_Decisions.md)). "At Least This High" (ALTH) marks are not kriged. They are lower bounds, checked against the finished surface.

## 6. Assumptions and their limits

* **One-dimensional.** Distance is measured *along the stream*. The water surface is assumed level along the direction of each FIS cross-section.
* **Additive residual.** Helene is modeled as the 1% surface *plus* an offset, not a multiple of it.
* **Variograms by stream size.** Where a basin has enough marks, variograms are fitted by class of drainage area. Basins with few marks use the French Broad variogram, scaled to their own marks.
* **The trend is only as good as the FIS.** Creeks with no flood study use a level estimated from the terrain and the drainage area. They are mapped as a separate, less certain layer (`release_v52/creeks`).
