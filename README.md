# Big Banks, Shallow Chains? — Replication Package

Replication data and code for:

> Fielnanda, R., Rafidah, & Ismail, S. (2026). *Big Banks, Shallow Chains? Islamic Banking Depth, Economic Structure, and Halal Food Exports in 23 OIC Countries.* Paper presented at the International Conference on Islamic Economics and Business (ICoIEB) 2026, Faculty of Islamic Economics and Business, UIN Sulthan Thaha Saifuddin Jambi.

A revised version of the paper is under peer review. Version 1.1.0 of this package adds the code and data for the analyses reported in that revision (see *Revision analyses* below); scripts 01–04 are unchanged.

Every table, figure and number reported in the paper can be reproduced from this repository. Nothing here depends on a subscription or a licensed database.

## What the study does

The paper asks whether a larger Islamic banking sector produces a stronger halal industry. Using an unbalanced panel of 23 OIC economies observed in four waves between 2020 and 2024 (79 country-year observations), it regresses halal food export capacity on the Islamic banking share of domestic banking assets. The unconditional association is statistically indistinguishable from zero across pooled OLS, random effects, two-way fixed effects and the between estimator; its interaction with fuel-export dependence is negative, significant with clustered standard errors and at the 10 per cent level under a wild cluster bootstrap.

## Repository layout

```
data/
  panel.csv        estimation panel, 79 country-year rows (Appendix A of the paper)
  panel_gov.csv    the same panel with the three Section 4.5 robustness variables added
  SOURCES.md       exact provenance of every series, including IFSB edition and chart numbers
code/
  01_build_panel.py            assembles data/panel.csv from the transcribed source values
  02_estimate_main.py          Tables 3-7 and the conditional marginal effects of Section 4.4
  03_estimate_governance.py    Section 4.5 robustness; writes data/panel_gov.csv
  04_figures.py                Figures 1-3 at 300 dpi
  05_reviewer_analyses.py      revision: small-sample inference, threshold uncertainty, endogeneity,
                               Mundlak test, shock checks, transcription checks, alternative scaling
  06_halal_outcome.py          revision: halal-relevant outcome (meat exports to OIC members)
  07_figures_rev.py            revision: Figures 1-3 of the revised manuscript into fig/
data/comtrade_meat_oic.csv     revision: aggregated UN Comtrade meat-export series
output/
  figures written by 04_figures.py
```

## Reproducing the results

```bash
git clone https://github.com/<user>/<repo>.git
cd <repo>
pip install -r requirements.txt

python code/01_build_panel.py          # rebuilds data/panel.csv
python code/02_estimate_main.py        # Tables 3-7, marginal effects, split samples
python code/03_estimate_governance.py  # Section 4.5 governance and openness checks
python code/04_figures.py              # Figures 1-3 into output/

# revision analyses (v1.1.0)
python code/05_reviewer_analyses.py    # about 6 minutes; set WCR_B and WCR_B_HEADLINE to change bootstrap replications
python code/06_halal_outcome.py        # under a minute
python code/07_figures_rev.py          # revised Figures 1-3 into fig/
```

Runtime is a few seconds per script. `01_build_panel.py` regenerates `data/panel.csv` from the values transcribed in the script itself, so the panel can be audited line by line without re-downloading anything.

## Variables

| Column | Definition | Source |
|---|---|---|
| `iso3`, `country`, `year` | country identifiers and wave | — |
| `lnfoodx` | natural log of food exports, current US$ (dependent variable) | WDI `TX.VAL.FOOD.ZS.UN` × `TX.VAL.MRCH.CD.WT` |
| `foodx`, `foodpct`, `merchx` | food exports in US$, as % of merchandise exports, merchandise exports | WDI |
| `ibshare` | Islamic banking assets as % of total domestic banking assets | IFSB Stability Reports (see `data/SOURCES.md`) |
| `ibshare_lag` | `ibshare` in the preceding wave | derived |
| `fuel` | fuel exports as % of merchandise exports | WDI `TX.VAL.FUEL.ZS.UN` |
| `lngdp`, `lngdppc`, `gdp`, `gdppc` | economy size and income | WDI `NY.GDP.MKTP.CD`, `NY.GDP.PCAP.KD` |
| `agri` | agriculture, forestry and fishing value added, % of GDP | WDI `NV.AGR.TOTL.ZS` |
| `infl` | consumer price inflation, annual % | WDI `FP.CPI.TOTL.ZG` |
| `credit` | domestic credit to the private sector, % of GDP | WDI `FS.AST.PRVT.GD.ZS` |
| `rq`, `goveff` | WGI regulatory quality and government effectiveness (in `panel_gov.csv`) | WGI `GOV_WGI_RQ.EST`, `GOV_WGI_GE.EST` |
| `open` | trade, % of GDP (in `panel_gov.csv`) | WDI `NE.TRD.GNFS.ZS` |

## Headline numbers (revised version)

| Specification | Coefficient | Clustered p | Bootstrap p | N |
|---|---|---|---|---|
| Pooled OLS with year effects (baseline), `ibshare` | −0.0095 | 0.449 | 0.504 | 79 |
| Random effects, `ibshare` | 0.0061 | 0.322 | — | 79 |
| Two-way fixed effects, `ibshare` | 0.0065 | 0.744 | — | 79 |
| Between estimator, `ibshare` | −0.0063 | 0.663 | — | 23 |
| `ibshare × fuel` interaction | −0.00078 | 0.013 | 0.073 | 79 |
| `ibshare × fuel`, pre-sample (2018–2019) fuel share | −0.00084 | 0.001 | 0.025 | 79 |
| Diversified economies only (fuel < 20%), `ibshare` | 0.0271 | 0.088 | 0.248 | 43 |
| Meat exports to OIC members (log), `ibshare` | 0.0060 | 0.732 | 0.753 | 76 |
| Meat exports to OIC members (log), `ibshare × fuel` | −0.00028 | 0.554 | 0.580 | 76 |

Bootstrap p-values are from the wild cluster restricted bootstrap with Webb weights (99,999 replications for the first and fifth rows, 9,999 otherwise). A cluster-robust Mundlak test rejects the random-effects assumption (χ² = 67.90, p < 0.001), so the revised paper uses pooled OLS as the baseline and accepts a conclusion only if it holds across all estimators; the earlier description of random effects as preferred is withdrawn.

## A note on the Islamic banking series

The IFSB publishes the Islamic banking share as a labelled bar chart rather than as a downloadable series, so `ibshare` was transcribed by hand. Each wave was transcribed twice, independently, and the two passes reconciled; the 2023 wave required resolution by external plausibility and by temporal consistency with the adjacent waves. The procedure and the one discrepancy it caught are documented in Section 3.5 of the paper and in `data/SOURCES.md`. The revised paper reports three sensitivity checks on the 2023 wave (dropping it, replacing it with the 2022–2024 midpoint, and using the rejected second-pass pairing), all produced by `code/05_reviewer_analyses.py`. Readers who find a discrepancy are asked to open an issue.

## Licence

Code is released under the MIT Licence (see `LICENSE`). The derived data files are released under CC BY 4.0; the underlying World Bank series are distributed by the World Bank under CC BY 4.0, UN Comtrade data are subject to the United Nations terms of use, and the IFSB figures are transcribed from publicly available reports and remain the property of the IFSB.

## Contact

Refky Fielnanda — refkyfielnanda@uinjambi.ac.id
