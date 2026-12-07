"""05_reviewer_analyses.py - additional analyses requested in the first-round review (JIMA-09-2026-0766).

Run from the repository root:  python code/05_reviewer_analyses.py
Reads data/panel.csv and data/panel_gov.csv; reads the pre-sample WDI values (2018-2019) from code/01_build_panel.py
without executing it. Set WCR_B (default 9999) and WCR_B_HEADLINE (default 99999) to change bootstrap replications.
Sections
  A. Small-sample inference: CR1 with t(G-1), wild cluster restricted bootstrap (Webb weights)
  B. Uncertainty around the fuel threshold: zero crossing (delta method + Fieller), region of
     significance under z, t(G-1) and wild cluster bootstrap
  C. Endogeneity / reverse causality: lagged share, 2SLS with lagged share, dynamic reverse regression
  D. Random vs fixed effects: Mundlak / correlated random effects test (cluster robust)
  E. Pandemic and commodity shocks: drop 2020, fuel x year, time-invariant pre-sample fuel
  F. Transcription sensitivity: drop 2023 wave, interpolate 2023, second-pass pairing
  G. Alternative outcome scalings
"""
import sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats as st

rng = np.random.default_rng(20261207)
import os
B = int(os.environ.get('WCR_B', 9999))
B_HEAD = int(os.environ.get('WCR_B_HEADLINE', 99999))
d0 = pd.read_csv('data/panel.csv')
core = ['lnfoodx', 'ibshare', 'lngdppc', 'lngdp', 'fuel', 'agri', 'infl']
d = d0.dropna(subset=core).copy()
d['year'] = d.year.astype(int)
fbar = d.fuel.mean()
d['ib_c'] = d.ibshare - d.ibshare.mean()
d['fuel_c'] = d.fuel - fbar
d['ibXfuel'] = d.ib_c * d.fuel_c

CTRL = 'lngdppc + lngdp + agri + infl'
F_BASE = f'lnfoodx ~ ibshare + {CTRL} + fuel + C(year)'
F_INT = f'lnfoodx ~ ib_c + fuel_c + ibXfuel + {CTRL} + C(year)'


def star(p):
    return '***' if p < .01 else '**' if p < .05 else '*' if p < .10 else ''


def fit(formula, data):
    return smf.ols(formula, data=data).fit(cov_type='cluster', cov_kwds={'groups': data.iso3})


def line(lbl, r, v):
    G = r.model.data.frame.iso3.nunique() if hasattr(r.model.data, 'frame') else np.nan
    print(f'  {lbl:52s} b={r.params[v]: .4f} se={r.bse[v]:.4f} p={r.pvalues[v]:.3f}{star(r.pvalues[v])} N={int(r.nobs)}')


# ---------------------------------------------------------------- matrices helpers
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


def small_sample_row(lbl, formula, data, var):
    r = fit(formula, data)
    G = data.iso3.nunique()
    t = r.params[var] / r.bse[var]
    p_t = 2 * (1 - st.t.cdf(abs(t), G - 1))
    _, _, _, p_w, _ = wcr(formula, data, var)
    print(f'  {lbl:44s} b={r.params[var]: .4f} se={r.bse[var]:.4f} G={G:2d} p_z={r.pvalues[var]:.3f} '
          f'p_t(G-1)={p_t:.3f} p_WCR={p_w:.3f}')
    return dict(label=lbl, b=r.params[var], se=r.bse[var], G=G, p_z=r.pvalues[var], p_t=p_t, p_wcr=p_w)


print('=' * 100)
print('A. SMALL-SAMPLE INFERENCE (CR1 SEs; p under normal, t(G-1), and wild cluster restricted bootstrap,')
print('   Webb 6-point weights, B = %d)' % B)
print('=' * 100)
lo = d[d.fuel < 20].copy(); hi = d[d.fuel >= 20].copy()
d['systemic'] = (d.ibshare >= 15).astype(int)
rows_A = []
rows_A.append(small_sample_row('Baseline pooled OLS: IBSHARE', F_BASE, d, 'ibshare'))
rows_A.append(small_sample_row('Interaction model: IBSHARE x FUEL', F_INT, d, 'ibXfuel'))
rows_A.append(small_sample_row('Interaction model: IBSHARE (centred)', F_INT, d, 'ib_c'))
rows_A.append(small_sample_row('Systemic dummy (>=15%)', f'lnfoodx ~ systemic + {CTRL} + fuel + C(year)', d, 'systemic'))
rows_A.append(small_sample_row('Low fuel (<20%): IBSHARE', F_BASE, lo, 'ibshare'))
rows_A.append(small_sample_row('High fuel (>=20%): IBSHARE', F_BASE, hi, 'ibshare'))
pd.DataFrame(rows_A).to_csv('out_A_smallsample.csv', index=False)
print('  countries switching across the 20% split:', sorted(set(lo.iso3) & set(hi.iso3)))
print('  low-fuel obs/countries:', len(lo), lo.iso3.nunique(), '| high-fuel:', len(hi), hi.iso3.nunique())

print('\n' + '=' * 100)
print('B. THRESHOLD UNCERTAINTY')
print('=' * 100)
m = fit(F_INT, d)
b1, b3 = m.params['ib_c'], m.params['ibXfuel']
V = m.cov_params()
v11, v33, v13 = V.loc['ib_c', 'ib_c'], V.loc['ibXfuel', 'ibXfuel'], V.loc['ib_c', 'ibXfuel']
z0 = fbar - b1 / b3
# delta method for c* = -b1/b3
grad = np.array([-1 / b3, b1 / b3 ** 2])
Vs = np.array([[v11, v13], [v13, v33]])
se_c = np.sqrt(grad @ Vs @ grad)
print(f'  zero crossing of marginal effect: fuel = {z0:.1f}%  (delta-method SE {se_c:.1f}; 95% CI {z0-1.96*se_c:.1f} to {z0+1.96*se_c:.1f})')
# Fieller interval for c with b1 + b3 c = 0, for a given critical value
G = d.iso3.nunique()


def fieller(crit):
    a = b3 ** 2 - crit ** 2 * v33
    bq = 2 * (b1 * b3 - crit ** 2 * v13)
    c = b1 ** 2 - crit ** 2 * v11
    disc = bq ** 2 - 4 * a * c
    if a <= 0 or disc < 0:
        return None
    r1 = (-bq - np.sqrt(disc)) / (2 * a); r2 = (-bq + np.sqrt(disc)) / (2 * a)
    return sorted([fbar + r1, fbar + r2])


print('  Fieller 95% interval for zero crossing (z):', [round(x, 1) for x in (fieller(1.96) or [])])
print('  Fieller 95% interval for zero crossing (t22):', [round(x, 1) for x in (fieller(st.t.ppf(.975, G - 1)) or [])])
print('  Fieller 90% interval for zero crossing (z):', [round(x, 1) for x in (fieller(1.645) or [])])


def region(crit):
    grid = np.linspace(0, 96.04, 9605)
    out = []
    for fv in grid:
        c = fv - fbar
        eff = b1 + b3 * c
        se = np.sqrt(v11 + c * c * v33 + 2 * c * v13)
        if abs(eff / se) > crit:
            out.append(fv)
    return (min(out), max(out)) if out else None


tcrit = st.t.ppf(.975, G - 1)
print(f'  region of significance, z (1.96):         {region(1.96)}')
print(f'  region of significance, t({G-1}) ({tcrit:.3f}): {region(tcrit)}')
print(f'  10% level z (1.645):                     {region(1.645)}')
print('  observations with fuel >= 84.9%:', int((d.fuel >= 84.9).sum()),
      'countries:', sorted(d.loc[d.fuel >= 84.9, 'iso3'].unique()))
print('  observations with fuel >= 50%:', int((d.fuel >= 50).sum()), 'countries:', d.loc[d.fuel >= 50, 'iso3'].nunique())
print('  max fuel in sample:', round(d.fuel.max(), 2))

# wild cluster (unrestricted) percentile-t bands for marginal effects on a grid
X, y, names, g = design(F_INT, d)
j1, j3 = names.index('ib_c'), names.index('ibXfuel')
bh = np.linalg.lstsq(X, y, rcond=None)[0]; uh = y - X @ bh; Vh = cr1(X, uh, g)
Gs = np.unique(g); gi = np.searchsorted(Gs, g); XtXi = np.linalg.inv(X.T @ X)
grid = np.array([0, 10, 20, 30, 40, 50, 60, 70, 80, 85, 90, 96])
cs = grid - fbar
eff_h = bh[j1] + bh[j3] * cs
se_h = np.sqrt(Vh[j1, j1] + cs ** 2 * Vh[j3, j3] + 2 * cs * Vh[j1, j3])
tstar = np.empty((B, len(grid)))
for i in range(B):
    w = rng.choice(WEBB, size=len(Gs))[gi]
    ys = X @ bh + uh * w
    bs = XtXi @ (X.T @ ys); us = ys - X @ bs; Vs_ = cr1(X, us, g)
    e = bs[j1] + bs[j3] * cs
    s = np.sqrt(Vs_[j1, j1] + cs ** 2 * Vs_[j3, j3] + 2 * cs * Vs_[j1, j3])
    tstar[i] = (e - eff_h) / s
print('\n  Conditional marginal effects with wild-cluster bootstrap-t p-values (symmetric):')
print(f"  {'fuel%':>6} {'dy/dx':>8} {'SE':>7} {'p_z':>6} {'p_t22':>6} {'p_boot':>7}")
rowsB = []
for k, fv in enumerate(grid):
    tt = eff_h[k] / se_h[k]
    pz = 2 * (1 - st.norm.cdf(abs(tt))); pt = 2 * (1 - st.t.cdf(abs(tt), G - 1))
    pb = (np.sum(np.abs(tstar[:, k]) >= abs(tt)) + 1) / (B + 1)
    rowsB.append(dict(fuel=fv, eff=eff_h[k], se=se_h[k], p_z=pz, p_t=pt, p_boot=pb))
    print(f'  {fv:6.0f} {eff_h[k]:8.4f} {se_h[k]:7.4f} {pz:6.3f} {pt:6.3f} {pb:7.3f}')
pd.DataFrame(rowsB).to_csv('out_B_margins.csv', index=False)

print('\n' + '=' * 100)
print('C. ENDOGENEITY AND REVERSE CAUSALITY')
print('=' * 100)
dl = d0.dropna(subset=core + ['ibshare_lag']).copy(); dl['year'] = dl.year.astype(int)
r = fit(f'lnfoodx ~ ibshare_lag + {CTRL} + fuel + C(year)', dl); line('C1 one-wave-lagged IBSHARE', r, 'ibshare_lag')
# lagged interaction
dl['ibl_c'] = dl.ibshare_lag - dl.ibshare_lag.mean(); dl['fuel_c'] = dl.fuel - dl.fuel.mean()
dl['iblXfuel'] = dl.ibl_c * dl.fuel_c
r = fit(f'lnfoodx ~ ibl_c + fuel_c + iblXfuel + {CTRL} + C(year)', dl); line('C2 lagged IBSHARE x FUEL', r, 'iblXfuel')
# 2SLS: ibshare instrumented by its one-wave lag
from linearmodels.iv import IV2SLS
dl2 = dl.copy()
dl2 = pd.concat([dl2, pd.get_dummies(dl2.year, prefix='y', drop_first=True).astype(float)], axis=1)
ycols = [c for c in dl2.columns if c.startswith('y_')]
exog = dl2[['lngdppc', 'lngdp', 'agri', 'infl', 'fuel'] + ycols].assign(const=1.0)
iv = IV2SLS(dl2.lnfoodx, exog, dl2[['ibshare']], dl2[['ibshare_lag']]).fit(cov_type='clustered', clusters=dl2.iso3)
fs = iv.first_stage.diagnostics
print(f"  C3 2SLS IBSHARE (instrument: one-wave lag)          b={iv.params['ibshare']: .4f} se={iv.std_errors['ibshare']:.4f} "
      f"p={iv.pvalues['ibshare']:.3f} N={int(iv.nobs)}")
print('     first stage:'); print(fs.round(4).to_string())
try:
    print('     Durbin-Wu-Hausman (robust) endogeneity test:', iv.wooldridge_regression)
except Exception as e:
    print('     wooldridge test failed', e)

# Reverse causality: does food-export capacity in the preceding calendar year predict the Islamic banking share?
import ast, types
bp = types.SimpleNamespace()
_tree = ast.parse(open(sys.argv[1] if len(sys.argv) > 1 else 'code/01_build_panel.py').read())
for _node in _tree.body:  # read literal dictionaries only; nothing is executed
    if isinstance(_node, ast.Assign) and isinstance(_node.value, ast.Dict) and len(_node.targets) == 1:
        try:
            setattr(bp, _node.targets[0].id, ast.literal_eval(_node.value))
        except Exception:
            pass
lagfx = []
for rr in d.itertuples():
    yprev = rr.year - 1
    fp = bp.foodpct.get(rr.iso3, {}).get(yprev, np.nan); mx = bp.merchx.get(rr.iso3, {}).get(yprev, np.nan)
    lagfx.append(np.log(fp / 100 * mx) if pd.notna(fp) and pd.notna(mx) else np.nan)
d['lnfoodx_l1'] = lagfx
dr = d.dropna(subset=['lnfoodx_l1']).copy()
r = fit(f'ibshare ~ lnfoodx_l1 + {CTRL} + fuel + C(year)', dr); line('C4 IBSHARE on lnFOODX(t-1), static', r, 'lnfoodx_l1')
drr = d0.dropna(subset=['ibshare_lag']).merge(d[['iso3', 'year', 'lnfoodx_l1']], on=['iso3', 'year']).dropna(subset=['lnfoodx_l1'] + core)
r = fit(f'ibshare ~ ibshare_lag + lnfoodx_l1 + {CTRL} + fuel + C(year)', drr); line('C5 IBSHARE on lag IBSHARE + lnFOODX(t-1)', r, 'lnfoodx_l1')
print('     persistence coefficient on lagged share:', round(r.params['ibshare_lag'], 3), 'N', int(r.nobs))
# Change regression: change in IB share between waves on lagged exports
drr['dib'] = drr.ibshare - drr.ibshare_lag
r = fit(f'dib ~ lnfoodx_l1 + {CTRL} + fuel + C(year)', drr); line('C6 change in IBSHARE on lnFOODX(t-1)', r, 'lnfoodx_l1')

print('\n' + '=' * 100)
print('D. MUNDLAK / CORRELATED RANDOM EFFECTS TEST')
print('=' * 100)
tv = ['ibshare', 'lngdppc', 'lngdp', 'fuel', 'agri', 'infl']
dm = d.copy()
for v in tv:
    dm[v + '_m'] = dm.groupby('iso3')[v].transform('mean')
fm = 'lnfoodx ~ ' + ' + '.join(tv) + ' + ' + ' + '.join(v + '_m' for v in tv) + ' + C(year)'
rm = fit(fm, dm)
R = ' , '.join(f'{v}_m = 0' for v in tv)
wt = rm.wald_test(R, scalar=True)
print(f'  joint test of country means (cluster-robust Wald): chi2={float(wt.statistic):.2f}, df={len(tv)}, p={float(wt.pvalue):.3f}')
ftest = rm.f_test(R)
print(f'  same as F with small-sample df: F={float(ftest.fvalue):.2f}, p={float(ftest.pvalue):.3f}')
print(f"  CRE within coefficient on IBSHARE: {rm.params['ibshare']:.4f} (se {rm.bse['ibshare']:.4f}, p {rm.pvalues['ibshare']:.3f});"
      f" between (mean) coefficient: {rm.params['ibshare_m']:.4f} (p {rm.pvalues['ibshare_m']:.3f})")
w1 = rm.wald_test('ibshare_m = 0', scalar=True)
print(f"  test IBSHARE mean alone p={float(w1.pvalue):.3f}")

print('\n' + '=' * 100)
print('E. PANDEMIC AND COMMODITY-PRICE SHOCKS')
print('=' * 100)
print('  Year dummies are in every pooled specification (2022, 2023, 2024 vs 2020).')
r = fit(F_BASE, d); print('  year effects in baseline:', {k: round(v, 3) for k, v in r.params.items() if k.startswith('C(')},
                          {k: round(v, 3) for k, v in r.pvalues.items() if k.startswith('C(')})
yd = r.wald_test(' , '.join(f'{k} = 0' for k in r.params.index if k.startswith('C(')), scalar=True)
print(f'  joint test year effects: chi2={float(yd.statistic):.2f} p={float(yd.pvalue):.3f}')
dx = d[d.year != 2020].copy()
dx['ib_c'] = dx.ibshare - dx.ibshare.mean(); dx['fuel_c'] = dx.fuel - dx.fuel.mean(); dx['ibXfuel'] = dx.ib_c * dx.fuel_c
r = fit(F_BASE, dx); line('E1 excluding 2020 wave: IBSHARE', r, 'ibshare')
r = fit(F_INT, dx); line('E2 excluding 2020 wave: IBSHARE x FUEL', r, 'ibXfuel')
r = fit(F_BASE.replace('+ fuel +', '+ fuel + fuel:C(year) +'), d); line('E3 fuel x year effects: IBSHARE', r, 'ibshare')
r = fit(F_INT + ' + fuel_c:C(year)', d); line('E4 fuel x year effects: IBSHARE x FUEL', r, 'ibXfuel')
# time-invariant pre-sample resource structure (2018-2019 mean of fuel share; earliest available otherwise)
pre = {}
for iso, s in bp.fuel.items():
    v = [s[y] for y in (2018, 2019) if y in s]
    pre[iso] = np.mean(v) if v else np.mean([s[y] for y in sorted(s)[:2]])
nopre = [iso for iso, s in bp.fuel.items() if not any(y in s for y in (2018, 2019))]
print('  countries without 2018-19 fuel data (earliest two years used):', nopre)
d['fuel_pre'] = d.iso3.map(pre)
d['fpre_c'] = d.fuel_pre - d.fuel_pre.mean(); d['ibXfpre'] = d.ib_c * d.fpre_c
r = fit(f'lnfoodx ~ ib_c + fpre_c + ibXfpre + {CTRL} + C(year)', d); line('E5 pre-sample (2018-19) fuel as moderator', r, 'ibXfpre')
print('     corr(fuel, fuel_pre)=', round(d.fuel.corr(d.fuel_pre), 3))
E5b1 = r.params['ib_c']; E5b3 = r.params['ibXfpre']

print('\n' + '=' * 100)
print('F. TRANSCRIPTION SENSITIVITY (2023 wave)')
print('=' * 100)
for lbl, data in [('F1 drop 2023 wave', d[d.year != 2023].copy())]:
    data['ib_c'] = data.ibshare - data.ibshare.mean(); data['fuel_c'] = data.fuel - data.fuel.mean(); data['ibXfuel'] = data.ib_c * data.fuel_c
    line(lbl + ': IBSHARE', fit(F_BASE, data), 'ibshare'); line(lbl + ': IBSHARE x FUEL', fit(F_INT, data), 'ibXfuel')
# interpolate 2023 from 2022 and 2024 where both exist (otherwise keep transcribed value)
di = d.copy()
w = d0.pivot(index='iso3', columns='year', values='ibshare')
def interp(r_):
    if r_.year != 2023: return r_.ibshare
    a, b_ = w.loc[r_.iso3, 2022], w.loc[r_.iso3, 2024]
    return (a + b_) / 2 if pd.notna(a) and pd.notna(b_) else r_.ibshare
di['ibshare'] = di.apply(interp, axis=1)
n_int = int(((di.year == 2023) & (di.ibshare != d.ibshare)).sum())
di['ib_c'] = di.ibshare - di.ibshare.mean(); di['fuel_c'] = di.fuel - di.fuel.mean(); di['ibXfuel'] = di.ib_c * di.fuel_c
line(f'F2 2023 replaced by 2022-24 midpoint ({n_int} obs): IBSHARE', fit(F_BASE, di), 'ibshare')
line('F2 ... IBSHARE x FUEL', fit(F_INT, di), 'ibXfuel')
print('  max abs gap between transcribed 2023 value and 2022-24 midpoint:',
      round((di.loc[di.year == 2023, 'ibshare'] - d.loc[d.year == 2023, 'ibshare']).abs().max(), 2),
      'country:', d.loc[(di.ibshare - d.ibshare).abs().idxmax(), 'iso3'])
ds = d.copy()
# the four reassignments documented in data/SOURCES.md; Qatar 2023 (assignment not documented) is excluded
alt = {'BRN': 74.96, 'SAU': 61.74, 'KWT': 32.14, 'MYS': 28.75}
for iso, v in alt.items():
    ds.loc[(ds.iso3 == iso) & (ds.year == 2023), 'ibshare'] = v
ds = ds[~((ds.iso3 == 'QAT') & (ds.year == 2023))].copy()
ds['ib_c'] = ds.ibshare - ds.ibshare.mean(); ds['fuel_c'] = ds.fuel - ds.fuel.mean(); ds['ibXfuel'] = ds.ib_c * ds.fuel_c
line('F3 second-pass 2023 pairing: IBSHARE', fit(F_BASE, ds), 'ibshare')
line('F3 ... IBSHARE x FUEL', fit(F_INT, ds), 'ibXfuel')
# reliability of the series: correlation between waves
print('  wave-to-wave correlation of IBSHARE:')
print(w[[2020, 2022, 2023, 2024]].corr().round(3).to_string())

print('\n' + '=' * 100)
print('G. ALTERNATIVE OUTCOME SCALING')
print('=' * 100)
d['foodgdp'] = d.foodx / d.gdp * 100
line('G1 DV food exports % of GDP: IBSHARE', fit(F_BASE.replace('lnfoodx ~', 'foodgdp ~'), d), 'ibshare')

print('\n' + '=' * 100)
print('H. BOOTSTRAP P-VALUES FOR TABLE 7, PANEL B AND HEADLINE COEFFICIENTS')
print('=' * 100)
gov = pd.read_csv('data/panel_gov.csv')
def prep(x, fcol='fuel', ib='ibshare'):
    x = x.copy(); x['ib_c'] = x[ib] - x[ib].mean(); x['fuel_c'] = x[fcol] - x[fcol].mean(); x['ibXfuel'] = x.ib_c * x.fuel_c; return x
dl3 = d0.dropna(subset=core + ['ibshare_lag']).copy(); dl3['year'] = dl3.year.astype(int)
dg = d.merge(gov[['iso3', 'year', 'rq']], on=['iso3', 'year'], how='left')
dg = prep(dg); dg['rq_c'] = dg.rq - dg.rq.mean(); dg['ibXrq'] = dg.ib_c * dg.rq_c
cases = [
    ('Baseline interaction (headline)', prep(d), F_INT, 'ibXfuel', B_HEAD),
    ('Pre-sample fuel (headline)', prep(d, 'fuel_pre'), F_INT, 'ibXfuel', B_HEAD),
    ('Excluding 2020 (headline)', prep(d[d.year != 2020]), F_INT, 'ibXfuel', B_HEAD),
    ('Baseline IBSHARE (headline)', d, F_BASE, 'ibshare', B_HEAD),
    ('Low fuel IBSHARE (headline)', d[d.fuel < 20], F_BASE, 'ibshare', B_HEAD),
    ('High fuel IBSHARE (headline)', d[d.fuel >= 20], F_BASE, 'ibshare', B_HEAD),
    ('Preceding-wave share x FUEL', prep(dl3, 'fuel', 'ibshare_lag'), F_INT, 'ibXfuel', B),
    ('Fuel x year effects', prep(d), F_INT + ' + fuel_c:C(year)', 'ibXfuel', B),
    ('Excluding 2023', prep(d[d.year != 2023]), F_INT, 'ibXfuel', B),
    ('2023 midpoint', prep(di), F_INT, 'ibXfuel', B),
    ('2023 second pass', prep(ds), F_INT, 'ibXfuel', B),
    ('Adding IBSHARE x RQ', dg, f'lnfoodx ~ ib_c + rq_c + ibXrq + fuel_c + ibXfuel + {CTRL} + C(year)', 'ibXfuel', B),
]
for lbl, x, f, v, bb in cases:
    b_, se_, t_, p_, G_ = wcr(f, x, v, B=bb)
    print(f'  {lbl:34s} b={b_: .5f} se={se_:.5f} G={G_} p_WCR={p_:.3f} (B={bb})')
