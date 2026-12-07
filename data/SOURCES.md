# Data provenance

Every series used in the paper is publicly available at no cost. This file records the exact source of each one so that any value in `panel.csv` and `panel_gov.csv` can be traced back and re-checked.

## 1. Islamic banking share of domestic banking assets (`ibshare`)

Transcribed from the bar chart "Islamic Banking Share in Total Banking Assets by Jurisdiction" published in the IFSB *Islamic Financial Services Industry Stability Report*. One wave is taken from each edition:

| Wave in `panel.csv` | Reference period of the chart | Source edition | Chart number |
|---|---|---|---|
| 2020 | 3Q 2020 | IFSI Stability Report 2021 | Chart 1.1.1 |
| 2022 | 4Q 2022 | IFSI Stability Report 2023 | Chart 2.1.2 |
| 2023 | 4Q 2023 | IFSI Stability Report 2024 | Chart 2.1.1.2 |
| 2024 | 3Q 2024 | IFSI Stability Report 2025 | Chart 1.1.1(A) |

The reports are downloadable from https://www.ifsb.org/publications/.

**The 2021 wave is deliberately excluded.** In the 2022 edition the jurisdictions below the 15 per cent systemic-importance threshold are not individually labelled, so their values cannot be read off the chart. Imputing them would have introduced measurement error into the key regressor.

**Verification procedure.** Each wave was transcribed twice, independently, and the two passes compared value by value.

- 2020, 2022 and 2024: the second pass reproduced the first exactly, country by country.
- 2023: the second pass returned the same set of values paired with different countries — assigning, for example, 74.96 per cent to Brunei and 61.74 per cent to Saudi Arabia, and 32.14 per cent to Kuwait and 28.75 per cent to Malaysia. The first pass was retained on two independent grounds:
  1. *External plausibility.* Saudi Arabia's Islamic banking share is documented at roughly three-quarters of domestic banking assets and Malaysia's at roughly one-third, which matches the first pass and contradicts the second.
  2. *Temporal consistency.* Kuwait's share is 51.0 per cent in 2022 and 60.6 per cent in 2024, so a 2023 value of 32.14 per cent is arithmetically impossible, whereas 55.68 per cent sits on trend. The same test places Malaysia at 32.14 per cent, between 31.0 in 2022 and 33.2 in 2024.

Every country series was then checked for monotonic plausibility across the four waves. The only discontinuity is Bahrain, which rises from 20.86 per cent in 2023 to 31.6 per cent in 2024 — consistent with the conversion of a large conventional balance sheet in that jurisdiction. The robustness checks confirm it drives no result.

## 2. World Bank series

All World Bank indicators were retrieved from the public API. The pattern is:

```
https://api.worldbank.org/v2/country/<ISO3 codes separated by ;>/indicator/<CODE>?format=json&date=2018:2024&per_page=200
```

| Variable | Indicator code | Notes |
|---|---|---|
| `foodpct` | `TX.VAL.FOOD.ZS.UN` | food exports, % of merchandise exports |
| `merchx` | `TX.VAL.MRCH.CD.WT` | merchandise exports, current US$ |
| `fuel` | `TX.VAL.FUEL.ZS.UN` | fuel exports, % of merchandise exports |
| `gdp` | `NY.GDP.MKTP.CD` | GDP, current US$ |
| `gdppc` | `NY.GDP.PCAP.KD` | GDP per capita, constant 2015 US$ |
| `agri` | `NV.AGR.TOTL.ZS` | agriculture, forestry, fishing value added, % of GDP |
| `infl` | `FP.CPI.TOTL.ZG` | consumer price inflation, annual % |
| `credit` | `FS.AST.PRVT.GD.ZS` | domestic credit to private sector, % of GDP |
| `open` | `NE.TRD.GNFS.ZS` | trade, % of GDP |

`foodx` is computed as `foodpct / 100 × merchx`; `lnfoodx`, `lngdp` and `lngdppc` are natural logarithms.

## 3. Worldwide Governance Indicators

The WGI series sit in a separate World Bank source and use prefixed indicator codes. The retrieval pattern is:

```
https://api.worldbank.org/v2/country/<ISO3 codes>/indicator/GOV_WGI_RQ.EST?format=json&date=2020:2024&per_page=200&source=3
```

| Variable | Indicator code | Notes |
|---|---|---|
| `rq` | `GOV_WGI_RQ.EST` | regulatory quality, point estimate, approx. −2.5 to +2.5 |
| `goveff` | `GOV_WGI_GE.EST` | government effectiveness, point estimate |

The unprefixed codes `RQ.EST` and `GE.EST` no longer resolve; the `GOV_WGI_` prefix and `source=3` are both required.

## 4. Sample construction

Included: OIC member economies that appear in the IFSB market-share charts and have food export data in the WDI.

Excluded and why:

- Iran, Sudan, Somalia — fully Islamic banking systems, so `ibshare` is constant at 100 and their trade data are incomplete.
- Algeria, Bangladesh, Iraq — food export data unavailable for the study period.

Missing values that reduce individual specifications:

- `credit` is unavailable for Bahrain, Kuwait, Saudi Arabia, Lebanon and Mauritania, so that robustness row rests on 60 observations.
- `open` is unavailable for Jordan and Nigeria throughout, and for the United Arab Emirates and Qatar in the later waves, so the openness specifications rest on 69 observations.

## 5. Accessed

All series were retrieved in August 2026. World Bank data are revised periodically, so values downloaded later may differ slightly from those recorded here; `panel.csv` is the frozen version on which the published results rest.

## 6. Halal-relevant outcome: UN Comtrade meat exports (added in v1.1.0)

`comtrade_meat_oic.csv` holds, for each reporter and year 2019–2024, exports of meat (HS chapter 02) and meat preparations (HS chapter 16) to all partners (`world_0216`, `world_02`) and to the 57 OIC member states excluding the reporter itself (`oic_0216`, `oic_02`), in current US$.

- Source: UN Comtrade (https://comtradeplus.un.org), reporter-recorded exports, HS as reported, annual frequency, partner = all, partner 2 = World, mode of transport = all, customs procedure = all. Value field: `primaryValue`.
- Downloaded 7 December 2026 as two files (2019–2021 and 2022–2024). The raw files are not redistributed; with the same query, `code/06_halal_outcome.py` rebuilds the aggregate if the raw CSVs are placed in `data/comtrade_raw/`.
- OIC membership is coded by M49 partner codes listed in `code/06_halal_outcome.py`.
- Coverage: Nigeria did not report for 2022–2024, so the meat-export regressions use 76 of the 79 estimation observations.
