"""02_estimate_main.py — Tables 3-7 and the conditional marginal effects of Section 4.4.

Run from the repository root:  python code/02_estimate_main.py
Reads data/panel.csv and prints every figure quoted in Sections 4.1 to 4.5.
"""

import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from linearmodels.panel import PanelOLS, RandomEffects, BetweenOLS
from statsmodels.stats.outliers_influence import variance_inflation_factor

pd.set_option('display.width', 200)
df = pd.read_csv('data/panel.csv')
core = ['lnfoodx','ibshare','lngdppc','lngdp','fuel','agri','infl']
d = df.dropna(subset=core).copy()
d['year'] = d.year.astype(int)

def stars(p):
    return '***' if p < .01 else '**' if p < .05 else '*' if p < .10 else ''

def show(name, res, params=None):
    print('\n===', name, '===')
    ps = params or [p for p in res.params.index if not p.startswith('C(') and p not in ('Intercept','const')]
    se = res.bse if hasattr(res, 'bse') else res.std_errors
    for p in ps:
        try:
            print(f'  {p:22s} {res.params[p]:>10.4f}  ({se[p]:.4f})  p={res.pvalues[p]:.4f} {stars(res.pvalues[p])}')
        except KeyError:
            pass
    try:
        print(f'  N={int(res.nobs)}  R2={res.rsquared:.4f}')
    except Exception:
        print(f'  N={int(res.nobs)}')

# ---------- 1. Pooled OLS, year dummies, cluster by country ----------
f1 = 'lnfoodx ~ ibshare + lngdppc + lngdp + fuel + agri + infl + C(year)'
m1 = smf.ols(f1, data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
show('1. Pooled OLS (country-clustered SE, year dummies)', m1)

# ---------- VIF ----------
X = d[['ibshare','lngdppc','lngdp','fuel','agri','infl']].astype(float)
Xc = sm.add_constant(X)
print('\nVIF:')
for i, c in enumerate(Xc.columns):
    if c != 'const':
        print(f'  {c:10s} {variance_inflation_factor(Xc.values, i):.2f}')

# ---------- panel setup ----------
p = d.set_index(['iso3','year'])
exog = sm.add_constant(p[['ibshare','lngdppc','lngdp','fuel','agri','infl']])
y = p['lnfoodx']

re = RandomEffects(y, exog).fit(cov_type='clustered', cluster_entity=True)
show('2. Random effects (clustered)', re)
print('  theta mean:', float(np.mean(re.theta.values)) if hasattr(re,'theta') else 'n/a')

fe = PanelOLS(y, exog.drop(columns='const'), entity_effects=True, time_effects=True, drop_absorbed=True)\
        .fit(cov_type='clustered', cluster_entity=True)
show('3. Fixed effects (entity + time, clustered)', fe)
print('  within R2:', round(fe.rsquared_within, 4), ' overall R2:', round(fe.rsquared_overall, 4))

be = BetweenOLS(y, exog).fit()
show('4. Between estimator (country means)', be)

# ---------- Hausman ----------
fe_h = PanelOLS(y, exog.drop(columns='const'), entity_effects=True).fit()
common = [c for c in fe_h.params.index if c in re.params.index]
b_diff = fe_h.params[common] - re.params[common]
v_diff = fe_h.cov.loc[common, common] - re.cov.loc[common, common]
try:
    stat = float(b_diff.values @ np.linalg.pinv(v_diff.values) @ b_diff.values)
    from scipy import stats as st
    dfree = np.linalg.matrix_rank(v_diff.values)
    print(f'\nHausman test: chi2={stat:.3f}, df={dfree}, p={1-st.chi2.cdf(stat, dfree):.4f}')
except Exception as e:
    print('Hausman failed:', e)

# ---------- 5. Lagged Islamic banking share ----------
dl = df.dropna(subset=['lnfoodx','ibshare_lag','lngdppc','lngdp','fuel','agri','infl']).copy()
m5 = smf.ols('lnfoodx ~ ibshare_lag + lngdppc + lngdp + fuel + agri + infl + C(year)',
             data=dl).fit(cov_type='cluster', cov_kwds={'groups': dl.iso3})
show('5. Pooled OLS with one-wave-lagged Islamic banking share', m5)

# ---------- 6. Interaction with resource dependence ----------
d['ib_c'] = d.ibshare - d.ibshare.mean()
d['fuel_c'] = d.fuel - d.fuel.mean()
d['ibXfuel'] = d.ib_c * d.fuel_c
m6 = smf.ols('lnfoodx ~ ib_c + fuel_c + ibXfuel + lngdppc + lngdp + agri + infl + C(year)',
             data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
show('6. Moderation: Islamic banking share x fuel-export dependence', m6)
b1, b3 = m6.params['ib_c'], m6.params['ibXfuel']
for q in [10, 25, 50, 75, 90]:
    fv = np.percentile(d.fuel, q)
    print(f'   marginal effect of IBSHARE at fuel p{q} ({fv:.1f}%): {b1 + b3*(fv - d.fuel.mean()):.4f}')

# ---------- 7. Robustness ----------
m7 = smf.ols('foodpct ~ ibshare + lngdppc + lngdp + fuel + agri + infl + C(year)',
             data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
show('7a. DV = food exports (% of merchandise exports)', m7)

dc = d.dropna(subset=['credit'])
m8 = smf.ols('lnfoodx ~ ibshare + lngdppc + lngdp + fuel + agri + infl + credit + C(year)',
             data=dc).fit(cov_type='cluster', cov_kwds={'groups': dc.iso3})
show('7b. Adding conventional credit depth', m8)

d2 = d[~d.iso3.isin(['MDV','DJI'])]
m9 = smf.ols('lnfoodx ~ ibshare + lngdppc + lngdp + fuel + agri + infl + C(year)',
             data=d2).fit(cov_type='cluster', cov_kwds={'groups': d2.iso3})
show('7c. Excluding small-island/entrepot outliers (MDV, DJI)', m9)

d3 = d[d.ibshare < 90]
m10 = smf.ols('lnfoodx ~ ibshare + lngdppc + lngdp + fuel + agri + infl + C(year)',
              data=d3).fit(cov_type='cluster', cov_kwds={'groups': d3.iso3})
show('7d. Excluding full-fledged Islamic systems (share > 90%)', m10)

# systemic dummy
d['systemic'] = (d.ibshare >= 15).astype(int)
m11 = smf.ols('lnfoodx ~ systemic + lngdppc + lngdp + fuel + agri + infl + C(year)',
              data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
show('7e. Binary: systemically important Islamic banking (>=15%)', m11)

print('\n--- correlation matrix ---')
print(d[['lnfoodx','ibshare','lngdppc','lngdp','fuel','agri','infl']].corr().round(3))
print('\n--- within vs between variation of ibshare ---')
g = d.groupby('iso3').ibshare
print('between SD:', round(g.mean().std(), 3), ' mean within SD:', round(g.std().mean(), 3))


print('\n' + '='*70)
print('CONDITIONAL MARGINAL EFFECTS AND SPLIT SAMPLES (Section 4.4)')
print('='*70)
m = smf.ols('lnfoodx ~ ib_c + fuel_c + ibXfuel + lngdppc + lngdp + agri + infl + C(year)',
            data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
V = m.cov_params(); b = m.params
i1, i3 = 'ib_c', 'ibXfuel'
fbar = d.fuel.mean()
print('mean fuel share = %.2f' % fbar)
print('\nConditional marginal effect of IBSHARE on ln(food exports):')
print(f"{'fuel %':>8} {'dy/dx':>9} {'SE':>8} {'t':>7} {'p':>8}   {'95% CI':>20}")
for fv in [0, 1, 2, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 96]:
    c = fv - fbar
    eff = b[i1] + b[i3]*c
    var = V.loc[i1,i1] + c*c*V.loc[i3,i3] + 2*c*V.loc[i1,i3]
    se = np.sqrt(var); t = eff/se; p = 2*(1-st.norm.cdf(abs(t)))
    print(f'{fv:8.0f} {eff:9.4f} {se:8.4f} {t:7.2f} {p:8.4f}   [{eff-1.96*se:7.4f},{eff+1.96*se:7.4f}]')

# Johnson-Neyman style: find fuel value where CI crosses zero
grid = np.linspace(0, 96, 9601)
sig = []
for fv in grid:
    c = fv - fbar
    eff = b[i1] + b[i3]*c
    se = np.sqrt(V.loc[i1,i1] + c*c*V.loc[i3,i3] + 2*c*V.loc[i1,i3])
    if abs(eff/se) > 1.96:
        sig.append((fv, eff))
if sig:
    lo = min(s[0] for s in sig); hi = max(s[0] for s in sig)
    print(f'\nRegion of significance (|z|>1.96) within fuel in [0,96]: {lo:.1f}% to {hi:.1f}%')
    print('  sign of effect in that region:', 'positive' if sig[0][1] > 0 else 'negative')
else:
    print('\nNo region of significance found.')

print('\n--- split samples ---')
for label, sub in [('Low fuel dependence (fuel < 20%)', d[d.fuel < 20]),
                   ('High fuel dependence (fuel >= 20%)', d[d.fuel >= 20])]:
    r = smf.ols('lnfoodx ~ ibshare + lngdppc + lngdp + agri + infl + fuel + C(year)',
                data=sub).fit(cov_type='cluster', cov_kwds={'groups': sub.iso3})
    print(f"\n{label}: N={int(r.nobs)}, countries={sub.iso3.nunique()}")
    for p_ in ['ibshare','lngdp','fuel','agri']:
        print(f'   {p_:10s} {r.params[p_]:>9.4f} ({r.bse[p_]:.4f}) p={r.pvalues[p_]:.4f}')
    print(f'   R2={r.rsquared:.4f}')

print('\n--- country means used in the analysis ---')
g = d.groupby(['iso3','country']).agg(ibshare=('ibshare','mean'), foodx_bn=('foodx', lambda s: s.mean()/1e9),
                                      foodpct=('foodpct','mean'), fuel=('fuel','mean'),
                                      gdppc=('gdppc','mean'), n=('lnfoodx','size')).round(2)
print(g.sort_values('ibshare', ascending=False).to_string())

print('\n--- descriptives for Table 3 ---')
cols = ['lnfoodx','foodx','foodpct','ibshare','gdppc','lngdp','fuel','agri','infl','credit']
desc = d[cols].describe().T[['count','mean','std','min','max']]
print(desc.round(3).to_string())
