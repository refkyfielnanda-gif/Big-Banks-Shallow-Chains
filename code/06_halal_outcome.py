"""06_halal_outcome.py - halal-relevant outcome requested in the first-round review (JIMA-09-2026-0766, R2.1).

Run from the repository root:  python code/06_halal_outcome.py
Outcome: exports of meat (HS 02) and meat preparations (HS 16) to the 57 OIC member states, the product groups in which
halal certification is a binding condition of market access. Source: UN Comtrade, reporter-reported exports,
HS as reported, annual, partner = all, 2019-2024 (downloaded 7 December 2026). Values in current US$ (primaryValue).
If the two raw Comtrade CSV files are present in data/comtrade_raw/, the script rebuilds data/comtrade_meat_oic.csv
from them; otherwise it reads the aggregated file. Set WCR_B (default 9999) to change bootstrap replications.
Sections
  I1. Coverage and correlation with the food-export proxy
  I2. Baseline (IBSHARE) and interaction (IBSHARE x FUEL) with ln OIC-bound meat exports as the outcome
  I3. Same specifications with ln food exports on the identical sample (comparability)
"""
import os, glob
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats as st

rng = np.random.default_rng(20261207)
B = int(os.environ.get('WCR_B', 9999))

# M49 codes of the 57 OIC member states (Palestine = 275)
OIC = {4, 8, 12, 31, 48, 50, 204, 96, 854, 120, 148, 174, 384, 262, 818, 266, 270, 324, 624, 328, 360, 364, 368, 400,
       398, 414, 417, 422, 434, 458, 462, 466, 478, 504, 508, 562, 566, 512, 586, 275, 634, 682, 686, 694, 706, 729,
       740, 760, 762, 768, 788, 792, 795, 800, 784, 860, 887}
assert len(OIC) == 57

raw = sorted(glob.glob('data/comtrade_raw/*.csv'))
if raw:
    t = pd.concat([pd.read_csv(f, encoding_errors='replace', low_memory=False) for f in raw])
    t['cmd'] = t.cmdCode.astype(str).str.zfill(2)
    t['v'] = t.primaryValue.astype(float)
    iso = t.groupby('reporterCode').reporterISO.first()
    rows = []
    for (r, y), g in t.groupby(['reporterCode', 'refYear']):
        w = g[g.partnerCode == 0]
        o = g[g.partnerCode.isin(OIC) & (g.partnerCode != r)]
        rows.append(dict(iso3=iso[r], year=y, world_0216=w.v.sum(), oic_0216=o.v.sum(),
                         world_02=w[w.cmd == '02'].v.sum(), oic_02=o[o.cmd == '02'].v.sum()))
    pd.DataFrame(rows).to_csv('data/comtrade_meat_oic.csv', index=False)
c = pd.read_csv('data/comtrade_meat_oic.csv')

d0 = pd.read_csv('data/panel.csv')
core = ['lnfoodx', 'ibshare', 'lngdppc', 'lngdp', 'fuel', 'agri', 'infl']
p = d0.dropna(subset=core).copy()
p['year'] = p.year.astype(int)
CTRL = 'lngdppc + lngdp + agri + infl'

def design(formula, data):
    m = smf.ols(formula, data=data)
    return m.exog, m.endog, list(m.exog_names), data.iso3.values


def cr1(X, u, g):
    n, k = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    G = np.unique(g)
    meat = np.zeros((k, k))
    for c in G:
        idx = g == c
        s = X[idx].T @ u[idx]
        meat += np.outer(s, s)
    nG = len(G)
    adj = nG / (nG - 1) * (n - 1) / (n - k)
    return adj * XtXi @ meat @ XtXi


WEBB = np.array([-np.sqrt(1.5), -1, -np.sqrt(.5), np.sqrt(.5), 1, np.sqrt(1.5)])


def wcr(formula, data, var, B=B, lincomb=None):
    """Wild cluster restricted bootstrap p-value for H0: b_var = 0 (Webb six-point weights)."""
    X, y, names, g = design(formula, data)
    j = names.index(var)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    u = y - X @ b
    V = cr1(X, u, g)
    t0 = b[j] / np.sqrt(V[j, j])
    Xr = np.delete(X, j, axis=1)
    br = np.linalg.lstsq(Xr, y, rcond=None)[0]
    ur = y - Xr @ br
    yhat_r = Xr @ br
    G = np.unique(g)
    gi = np.searchsorted(G, g)
    XtXi = np.linalg.inv(X.T @ X)
    tb = np.empty(B)
    for i in range(B):
        w = rng.choice(WEBB, size=len(G))[gi]
        ys = yhat_r + ur * w
        bs = XtXi @ (X.T @ ys)
        us = ys - X @ bs
        Vs = cr1(X, us, g)
        tb[i] = bs[j] / np.sqrt(Vs[j, j])
    p = (np.sum(np.abs(tb) >= abs(t0)) + 1) / (B + 1)
    return b[j], np.sqrt(V[j, j]), t0, p, len(G)



def est(dv, x, lbl):
    x = x.dropna(subset=[dv]).copy()
    x['ib_c'] = x.ibshare - x.ibshare.mean()
    x['fuel_c'] = x.fuel - x.fuel.mean()
    x['ibXfuel'] = x.ib_c * x.fuel_c
    for f, v in [(f'{dv} ~ ibshare + {CTRL} + fuel + C(year)', 'ibshare'),
                 (f'{dv} ~ ib_c + fuel_c + ibXfuel + {CTRL} + C(year)', 'ibXfuel')]:
        r = smf.ols(f, data=x).fit(cov_type='cluster', cov_kwds={'groups': x.iso3})
        b, se, t0, pw, G = wcr(f, x, v)
        print(f'  {lbl:40s} {v:8s} b={r.params[v]: .5f} se={r.bse[v]:.5f} p={r.pvalues[v]:.3f} '
              f'p_t(G-1)={2 * (1 - st.t.cdf(abs(t0), G - 1)):.3f} p_WCR={pw:.3f} N={int(r.nobs)} G={G} R2={r.rsquared:.3f}')


print('=' * 100); print('I1. COVERAGE'); print('=' * 100)
m = p.merge(c, on=['iso3', 'year'], how='left')
miss = m[m.oic_0216.isna()]
print('  panel observations without Comtrade data:', list(zip(miss.iso3, miss.year)))
d = m[m.oic_0216 > 0].copy()
d['ln_oic'] = np.log(d.oic_0216)
d['ln_oic02'] = np.log(d.oic_02.where(d.oic_02 > 0))
print(f'  estimation sample N={len(d)}, countries={d.iso3.nunique()}')
print(f'  mean OIC-bound meat exports: US$ {d.oic_0216.mean() / 1e6:.1f} million; median {d.oic_0216.median() / 1e6:.1f}')
print(f'  share of HS 02+16 exports going to OIC partners (median): {(d.oic_0216 / d.world_0216).median():.3f}')
print(f'  correlation ln food exports vs ln OIC-bound meat exports: {d.lnfoodx.corr(d.ln_oic):.3f}')
print(f'  HS 02 only, zero OIC-bound exports (dropped): {list(zip(d[d.ln_oic02.isna()].iso3, d[d.ln_oic02.isna()].year))}')

print('=' * 100); print('I2. HALAL-RELEVANT OUTCOME'); print('=' * 100)
est('ln_oic', d, 'ln OIC-bound meat exports (HS 02+16)')
est('ln_oic02', d, 'ln OIC-bound fresh meat exports (HS 02)')
print('=' * 100); print('I3. FOOD-EXPORT PROXY ON THE SAME SAMPLE'); print('=' * 100)
est('lnfoodx', d, 'ln food exports (same N)')
