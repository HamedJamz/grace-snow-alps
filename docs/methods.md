# Methods, sensitivity tests and references

## Steps and the literature behind them

| Step | What is done | Based on |
|---|---|---|
| Satellite gravimetry | Monthly gravity fields from GRACE / GRACE-FO | Tapley et al. (2004); Landerer et al. (2020); Tapley et al. (2019) |
| Gravity → water storage | Stokes coefficients to equivalent water height (thin-layer approximation) | Wahr et al. (1998) |
| Filtering | Anisotropic decorrelation filters (DDK / VDK) – done by GravIS | Swenson & Wahr (2006); Kusche (2007); Kusche et al. (2009); Horvath et al. (2018) |
| Background corrections | C20/C30 from SLR, degree-1, GIA (ICE-6G_D), AOD1B de-aliasing – done by GravIS | Dahle et al. (2025); Swenson et al. (2008); Peltier et al. (2018); Dobslaw et al. (2017) |
| Leakage | Not corrected; discussed and tested with smoothed model output | Landerer & Swenson (2012); Dobslaw et al. (2020) |
| Uncertainty of GravIS TWS | `std_tws` layer and spatial covariance model | Boergens et al. (2020, GEM) |
| Snow and soil moisture | ERA5-Land SWE and soil water layers | Muñoz-Sabater et al. (2021); C3S (2019) |
| Known limits of reanalysis snow | Biases in complex terrain | Monteiro & Morin (2023); Kouki et al. (2023) |
| Seasonal / trend model | Least squares: offset, trend, annual, semi-annual | Humphrey et al. (2016); Tapley et al. (2019) |
| Trend uncertainty | Effective sample size from lag-1 autocorrelation | Santer et al. (2000) |
| Spatial smoothing test | Isotropic Gaussian kernel on the sphere | Jekeli (1981); Wahr et al. (1998) |
| Context for the TWS trend | Alpine glacier mass loss; Central European droughts (no attribution is made) | Sommer et al. (2020); Boergens et al. (2020, GRL) |
| Local scale / Zugspitze | Superconducting gravimeter as hydrological sensor | Voigt et al. (2021) |

## Formulas

**Seasonal and trend model** (t in decimal years, t₀ = 2010):

y(t) = a + b (t − t₀) + c₁ cos 2πt + s₁ sin 2πt + c₂ cos 4πt + s₂ sin 4πt

Annual amplitude A = √(c₁² + s₁²); time of the annual maximum t_max = atan2(s₁, c₁) / 2π.

**Trend error with autocorrelation** (Santer et al., 2000): with r₁ the lag-1 autocorrelation of
the residuals, n_eff = n (1 − r₁)/(1 + r₁) and σ_b,AR1 = σ_b,formal · √((n − p)/(n_eff − p)),
p = 6 fitted parameters.

**Gaussian kernel** (Jekeli, 1981): W(ψ) ∝ exp(−b (1 − cos ψ)), b = ln 2 / (1 − cos(r/R)),
with ψ the spherical distance, r the half-weight radius and R = 6371 km.

**Area weights:** w ∝ cos φ for a regular latitude–longitude grid.

**Mass from water height:** 1 mm over 1 km² = 10⁻⁶ Gt (1 Gt = 1 km³ of water).

**Soil water storage:** S = Σᵢ θᵢ dᵢ with layer thicknesses 0.07, 0.21, 0.72 and 1.89 m
(ERA5-Land; Muñoz-Sabater et al., 2021).

## Choices and their reasons

- **Region.** Snow-dominated cells are selected objectively by the mean yearly SWE maximum (≥ 50 mm).
  Cells need a complete record in both GRACE products.
- **Months.** Two solutions in one calendar month (2011-10 and 2015-04) are averaged. Missing months
  stay empty and are never interpolated. All series use the GRACE months only and are anomalies relative
  to 2002-04 to 2020-03, the GravIS reference period.
- **GravIS processing.** Anisotropic VDK filters; C20 and partly C30 from SLR; degree-1 terms added; GIA
  removed (ICE-6G_D); non-tidal atmosphere and ocean removed (AOD1B RL06). TWS is not corrected for leakage.

![GRACE annual amplitude](../figures/fig1_grace_tws_annual_amplitude.png)
![ERA5-Land March SWE and the 1° grid](../figures/fig2_era5_march_swe_alps.png)
![Time series](../figures/fig3_alps_time_series.png)

## Time alignment of the two GRACE products

GFZ has 258 monthly values and COST-G 257; only August 2026 is missing in COST-G. The solution dates of
common months differ by at most 5 days. On the 257 common months the GFZ trend is −7.6 instead of
−7.7 mm/yr, so the extra month does not matter.

## Leakage

GravIS contains a layer described as "spatial leakage contained in tws", estimated from differences
between filters of different strength. The technical note gives no sign convention for a correction.
The wording suggests TWS − leakage. In the European subset, the layer is also negatively correlated with
TWS (median r = −0.4, one-off test), as expected for *more smoothed minus less smoothed*. The opposite sign is listed so that the reader
can see how much depends on this reading (`outputs/sensitivity_leakage.csv`).

| Product | Series | Annual amplitude | Trend |
|---|---|---|---|
| GFZ RL06 | TWS (used) | 58 mm | −7.7 ± 0.9 mm/yr |
| GFZ RL06 | TWS − leakage | 36 mm | −11.9 ± 1.1 mm/yr |
| GFZ RL06 | TWS + leakage | 86 mm | −3.5 ± 0.5 mm/yr |
| COST-G RL02 | TWS (used) | 60 mm | −6.8 ± 1.1 mm/yr |
| COST-G RL02 | TWS − leakage | 54 mm | −8.2 ± 1.2 mm/yr |
| COST-G RL02 | TWS + leakage | 67 mm | −5.4 ± 0.7 mm/yr |

The decline appears in all six cases, but its size varies by a factor of three. The ± values do not
include leakage. The uncorrected series is used in the README because the leakage layer has no stated
uncertainty and its scaling amplifies noise.

## Trends by period

From `outputs/trend_by_period.csv`, in mm/yr (Gt/yr for TWS in brackets):

| Period | TWS, GFZ | SWE | Soil moisture |
|---|---|---|---|
| 2002-04 to 2026-08 | −7.7 ± 0.9 (−1.37 ± 0.16) | −0.8 ± 1.0 | +0.2 ± 0.5 |
| 2002-04 to 2014-12 | −2.4 ± 2.1 (−0.43 ± 0.37) | +1.6 ± 3.0 | +2.2 ± 1.3 |
| 2002-04 to 2017-06 | −4.5 ± 1.7 (−0.80 ± 0.29) | −0.9 ± 2.5 | +1.5 ± 1.0 |
| 2018-06 to 2026-08 | −8.8 ± 5.7 (−1.57 ± 1.02) | −6.8 ± 4.8 | −0.7 ± 2.2 |

**Comparison with glaciers.** Sommer et al. (2020) give a mass change of Alpine glaciers of
−1.3 ± 0.2 Gt/yr for 2000–2014. The full-period TWS trend has a similar size, but it covers other years.
In nearly the same period (2002–2014) the TWS trend is only −0.43 ± 0.37 Gt/yr. The similar numbers
therefore do not show that glacier melt explains the TWS decline.

## Sensitivity of amplitudes

| SWE threshold | Cells | TWS amplitude | SWE amplitude | TWS trend |
|---|---|---|---|---|
| 30 mm | 28 | 59 mm | 83 mm | −7.5 mm/yr |
| 50 mm (used) | 21 | 58 mm | 108 mm | −7.7 mm/yr |
| 100 mm | 18 | 57 mm | 122 mm | −7.7 mm/yr |

| Gaussian radius | 150 km | 200 km | 300 km | 400 km |
|---|---|---|---|---|
| Amplitude of smoothed SWE | 57 mm | 45 mm | 29 mm | 20 mm |

The ERA5-Land subset ends at 4–18°E and 43–49°N, and snow outside it is set to zero before smoothing.
Filling the outside with the mean of low-snow cells changes the smoothed amplitudes by less than 1 mm (one-off
test, not part of `run_analysis.py`).

## Zugspitze

The annual SWE amplitude is about 150 mm at the nearest ERA5-Land point, 130 mm for the 1° cell and
50 mm for GRACE TWS in the same cell. This shows the scale gap between a mountain site and satellite
gravimetry. The site hosts a superconducting gravimeter (Voigt et al., 2021); its data are not used here.

![Zugspitze](../figures/fig5_zugspitze_scale.png)

## References

- Boergens, E., Dobslaw, H., Dill, R. (2019): GFZ GravIS RL06 Continental Water Storage Anomalies. V. 0006. GFZ Data Services. https://doi.org/10.5880/GFZ.GRAVIS_06_L3_TWS
- Boergens, E., Dobslaw, H., Dill, R. (2025): COST-G GravIS RL02 Terrestrial Water Storage Anomalies. GFZ Data Services. https://doi.org/10.5880/COST-G.GRAVIS_02_L3_TWS
- Boergens, E., Dobslaw, H., Dill, R., Thomas, M., Dahle, C., Flechtner, F. (2020): Modelling spatial covariances for terrestrial water storage variations verified with synthetic GRACE-FO data. *GEM – International Journal on Geomathematics*, 11, 24. https://doi.org/10.1007/s13137-020-00160-0
- Boergens, E., Güntner, A., Dobslaw, H., Dahle, C. (2020): Quantifying the Central European droughts in 2018 and 2019 with GRACE Follow-On. *Geophysical Research Letters*, 47, e2020GL087285. https://doi.org/10.1029/2020GL087285
- Dahle, C., Boergens, E., Sasgen, I., et al. (2025): GravIS: mass anomaly products from satellite gravimetry. *Earth System Science Data*, 17, 611–631. https://doi.org/10.5194/essd-17-611-2025
- Dobslaw, H., Bergmann-Wolf, I., Dill, R., et al. (2017): A new high-resolution model of non-tidal atmosphere and ocean mass variability for de-aliasing of satellite gravity observations: AOD1B RL06. *Geophysical Journal International*, 211, 263–269. https://doi.org/10.1093/gji/ggx302
- Dobslaw, H., Dill, R., Bagge, M., et al. (2020): Gravitationally consistent mean barystatic sea level rise from leakage-corrected monthly GRACE data. *Journal of Geophysical Research: Solid Earth*, 125, e2020JB020923. https://doi.org/10.1029/2020JB020923
- Horvath, A., Murböck, M., Pail, R., Horwath, M. (2018): Decorrelation of GRACE time variable gravity field solutions using full covariance information. *Geosciences*, 8, 323. https://doi.org/10.3390/geosciences8090323
- Humphrey, V., Gudmundsson, L., Seneviratne, S. I. (2016): Assessing global water storage variability from GRACE: trends, seasonal cycle, subseasonal anomalies and extremes. *Surveys in Geophysics*, 37, 357–395. https://doi.org/10.1007/s10712-016-9367-1
- Jekeli, C. (1981): Alternative methods to smooth the Earth's gravity field. Report 327, Dept. of Geodetic Science and Surveying, Ohio State University.
- Kouki, K., Luojus, K., Riihelä, A. (2023): Evaluation of snow cover properties in ERA5 and ERA5-Land with several satellite-based datasets in the Northern Hemisphere in spring 1982–2018. *The Cryosphere*, 17, 5007–5026. https://doi.org/10.5194/tc-17-5007-2023
- Kusche, J. (2007): Approximate decorrelation and non-isotropic smoothing of time-variable GRACE-type gravity field models. *Journal of Geodesy*, 81, 733–749. https://doi.org/10.1007/s00190-007-0143-3
- Kusche, J., Schmidt, R., Petrovic, S., Rietbroek, R. (2009): Decorrelated GRACE time-variable gravity solutions by GFZ, and their validation using a hydrological model. *Journal of Geodesy*, 83, 903–913. https://doi.org/10.1007/s00190-009-0308-3
- Landerer, F. W., Swenson, S. C. (2012): Accuracy of scaled GRACE terrestrial water storage estimates. *Water Resources Research*, 48, W04531. https://doi.org/10.1029/2011WR011453
- Landerer, F. W., Flechtner, F. M., Save, H., et al. (2020): Extending the global mass change data record: GRACE Follow-On instrument and science data performance. *Geophysical Research Letters*, 47, e2020GL088306. https://doi.org/10.1029/2020GL088306
- Monteiro, D., Morin, S. (2023): Multi-decadal analysis of past winter temperature, precipitation and snow cover data in the European Alps from reanalyses, climate models and observational datasets. *The Cryosphere*, 17, 3617–3660. https://doi.org/10.5194/tc-17-3617-2023
- Copernicus Climate Change Service (2019): ERA5-Land monthly averaged data from 1950 to present. C3S Climate Data Store. https://doi.org/10.24381/cds.68d2bb30
- Muñoz-Sabater, J., Dutra, E., Agustí-Panareda, A., et al. (2021): ERA5-Land: a state-of-the-art global reanalysis dataset for land applications. *Earth System Science Data*, 13, 4349–4383. https://doi.org/10.5194/essd-13-4349-2021
- Peltier, W. R., Argus, D. F., Drummond, R. (2018): Comment on "An assessment of the ICE-6G_C (VM5a) glacial isostatic adjustment model" by Purcell et al. *Journal of Geophysical Research: Solid Earth*, 123, 2019–2028. https://doi.org/10.1002/2016JB013844
- Santer, B. D., Wigley, T. M. L., Boyle, J. S., et al. (2000): Statistical significance of trends and trend differences in layer-average atmospheric temperature time series. *Journal of Geophysical Research*, 105(D6), 7337–7356. https://doi.org/10.1029/1999JD901105
- Sommer, C., Malz, P., Seehaus, T. C., Lippl, S., Zemp, M., Braun, M. H. (2020): Rapid glacier retreat and downwasting throughout the European Alps in the early 21st century. *Nature Communications*, 11, 3209. https://doi.org/10.1038/s41467-020-16818-0
- Swenson, S., Wahr, J. (2006): Post-processing removal of correlated errors in GRACE data. *Geophysical Research Letters*, 33, L08402. https://doi.org/10.1029/2005GL025285
- Swenson, S., Chambers, D., Wahr, J. (2008): Estimating geocenter variations from a combination of GRACE and ocean model output. *Journal of Geophysical Research: Solid Earth*, 113, B08410. https://doi.org/10.1029/2007JB005338
- Tapley, B. D., Bettadpur, S., Ries, J. C., Thompson, P. F., Watkins, M. M. (2004): GRACE measurements of mass variability in the Earth system. *Science*, 305, 503–505. https://doi.org/10.1126/science.1099192
- Tapley, B. D., Watkins, M. M., Flechtner, F., et al. (2019): Contributions of GRACE to understanding climate change. *Nature Climate Change*, 9, 358–369. https://doi.org/10.1038/s41558-019-0456-2
- Voigt, C., Schulz, K., Koch, F., et al. (2021): Technical note: Introduction of a superconducting gravimeter as novel hydrological sensor for the Alpine research catchment Zugspitze. *Hydrology and Earth System Sciences*, 25, 5047–5064. https://doi.org/10.5194/hess-25-5047-2021
- Wahr, J., Molenaar, M., Bryan, F. (1998): Time variability of the Earth's gravity field: hydrological and oceanic effects and their possible detection using GRACE. *Journal of Geophysical Research*, 103(B12), 30205–30230. https://doi.org/10.1029/98JB02844
