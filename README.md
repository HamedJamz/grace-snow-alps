# Snow and water storage in the Alps from GRACE/GRACE-FO and ERA5-Land

## Research question

How does the seasonal water storage signal of GRACE/GRACE-FO over the Alps compare with modelled snow,
and how much of a mountain snow signal can satellite gravimetry resolve?

## Key findings

Region: 21 snowy 1° cells (≈179,000 km²), April 2002 to August 2026, 258 months.

| Series | Annual amplitude | Annual maximum | Trend (± 1σ, corrected for autocorrelation) |
|---|---|---|---|
| Total water storage (TWS), GFZ RL06 | 58 mm | mid-March | −7.7 ± 0.9 mm/yr |
| Total water storage (TWS), COST-G RL02 | 60 mm | mid-March | −6.8 ± 1.1 mm/yr |
| Snow water equivalent (SWE), ERA5-Land | 108 mm | early March | −0.8 ± 1.0 mm/yr |
| Soil moisture (0–2.89 m), ERA5-Land | 13 mm | May | +0.2 ± 0.5 mm/yr |

**Observed or computed**

1. TWS and snow both peak in March, but modelled snow has almost twice the annual amplitude of TWS.
2. Smoothing the snow field to GRACE-like resolution reduces its amplitude from 108 mm to 57 mm (150 km
   Gaussian) or 29 mm (300 km).
3. TWS declines while ERA5-Land snow and soil moisture show no significant trend.
4. **The size of the TWS trend is not well constrained.** GravIS provides an estimate of the leakage
   contained in TWS. In this region it is as large as the signal (RMS 75 mm for GFZ, 26 mm for COST-G).
   Subtracting it changes the trends to −11.9 and −8.2 mm/yr.

**Interpretation (not tested here)**

- The lower TWS amplitude is consistent with the damping of narrow signals by GRACE filtering. Snow
  biases of the reanalysis and meltwater leaving the region could also contribute.
- TWS also contains glaciers, groundwater and surface water, which are not modelled here. The comparison
  can therefore neither attribute the decline nor give a "snow share" of TWS.

![Mean seasonal cycle](figures/fig4_alps_seasonal_cycle.png)

## Data

| Data | Source |
|---|---|
| GravIS TWS, GFZ RL06 (v0006) | [10.5880/GFZ.GRAVIS_06_L3_TWS](https://doi.org/10.5880/GFZ.GRAVIS_06_L3_TWS), CC BY 4.0 |
| GravIS TWS, COST-G RL02 (v0001) | [10.5880/COST-G.GRAVIS_02_L3_TWS](https://doi.org/10.5880/COST-G.GRAVIS_02_L3_TWS), CC BY 4.0 |
| ERA5-Land monthly means: SWE, soil moisture | [10.24381/cds.68d2bb30](https://doi.org/10.24381/cds.68d2bb30) |

## Method

1. ERA5-Land (0.1°) is averaged to the 1° GRACE grid. Glacier points, which carry a fixed 10 m of water
   equivalent, are removed.
2. The region is every cell in 5–16.5°E, 43.5–48.5°N with a mean yearly snow maximum of at least 50 mm.
3. Offset, trend, annual and semi-annual terms are fitted by least squares. Trend errors use an
   effective sample size (Santer et al., 2000).
4. ERA5-Land snow is smoothed with Gaussians of 150–400 km radius as a simple stand-in for the GRACE
   filters.

Reasons, formulas and all sensitivity tests: [`docs/methods.md`](docs/methods.md).

## Validation and robustness

- The two GRACE products use the same solution dates and correlate with r = 0.98. COST-G is a
  combination that includes the GFZ solution, so this is not independent evidence.
- Changing the snow threshold (30, 50, 100 mm) changes the TWS amplitude by 2 mm and the trend by 0.2 mm/yr.
- A block bootstrap gives trend errors of 0.9 (GFZ) and 0.8 mm/yr (COST-G), slightly below those in the table.
- **Missing:** a comparison with snow observations and with an independent leakage model.

## Limitations

- ERA5-Land is a model and has known snow biases in high mountains.
- 35 months are missing, including the 11-month gap between the missions.
- The Gaussian is only a proxy for the anisotropic GravIS filters.
- The trend is not constant in time: −2.4 ± 2.1 mm/yr for 2002–2014 against −7.7 ± 0.9 mm/yr for the
  whole period.

## Reproduce

```bash
pip install -r requirements.txt
python -m pytest
python run_analysis.py      # writes figures/ and outputs/, stops with an error if a check fails
```

All input subsets are included. [`notebooks/01_grace_snow_alps.ipynb`](notebooks/01_grace_snow_alps.ipynb)
shows the same workflow step by step. Tested with Python 3.12 and 3.13.

## Origin of the components

| Component | Origin |
|---|---|
| Gravity fields, filtering, corrections and TWS grids | GravIS (GFZ, COST-G) |
| Snow and soil moisture | ERA5-Land |
| Harmonic fit, trend error correction, Gaussian kernel | published methods, implemented in `src/` |
| Region, comparison, sensitivity tests, code and figures | this project |

The December 2026 revision (leakage and period tests, unit tests and documentation) was made with the
help of an AI assistant (Claude, Anthropic).

## References and licence

References: [`docs/methods.md`](docs/methods.md#references) and
[`docs/references.bib`](docs/references.bib). Code: MIT. Data keep their own licences.

Hamed Jamalzehi, Graduate Student, Geodesy and Geoinformation Science, TU Berlin
