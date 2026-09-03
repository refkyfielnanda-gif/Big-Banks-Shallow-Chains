"""04_figures.py — produces Figures 1-3 at 300 dpi.

Run from the repository root:  python code/04_figures.py
Writes output/fig1_marginal_effects.png, output/fig2_scatter.png, output/fig3_hfim.png
"""

import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({'font.family': 'DejaVu Serif', 'font.size': 9,
                     'axes.edgecolor': '#444444', 'axes.linewidth': .8})

df = pd.read_csv('data/panel.csv')
core = ['lnfoodx','ibshare','lngdppc','lngdp','fuel','agri','infl']
d = df.dropna(subset=core).copy(); d['year'] = d.year.astype(int)
d['ib_c'] = d.ibshare - d.ibshare.mean(); d['fuel_c'] = d.fuel - d.fuel.mean()
d['ibXfuel'] = d.ib_c * d.fuel_c
m = smf.ols('lnfoodx ~ ib_c + fuel_c + ibXfuel + lngdppc + lngdp + agri + infl + C(year)',
            data=d).fit(cov_type='cluster', cov_kwds={'groups': d.iso3})
V, b, fbar = m.cov_params(), m.params, d.fuel.mean()

# ---- Figure 1: conditional marginal effect ----
grid = np.linspace(0, 96, 300)
eff, lo, hi = [], [], []
for fv in grid:
    c = fv - fbar
    e = b['ib_c'] + b['ibXfuel']*c
    se = np.sqrt(V.loc['ib_c','ib_c'] + c*c*V.loc['ibXfuel','ibXfuel'] + 2*c*V.loc['ib_c','ibXfuel'])
    eff.append(e); lo.append(e-1.96*se); hi.append(e+1.96*se)

fig, ax = plt.subplots(figsize=(6.2, 3.5), dpi=300)
ax.fill_between(grid, lo, hi, color='#9BB7D4', alpha=.45, label='95% confidence interval')
ax.plot(grid, eff, color='#1F4E79', lw=1.8, label='Marginal effect of Islamic banking market share')
ax.axhline(0, color='#A0A0A0', lw=.9, ls='--')
ax.plot(d.fuel, np.full(len(d), ax.get_ylim()[0]), '|', color='#666666', ms=5, alpha=.6)
ax.set_xlabel('Fuel exports (% of merchandise exports)')
ax.set_ylabel('Effect on ln(food exports)')
ax.set_title('Conditional marginal effect of Islamic banking market share\non halal food export capacity', fontsize=10)
ax.legend(frameon=False, fontsize=8, loc='upper right')
ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig('output/fig1_marginal_effects.png'); plt.close(fig)

# ---- Figure 2: scatter of country means ----
g = d.groupby(['iso3']).agg(ib=('ibshare','mean'), lf=('lnfoodx','mean'), fu=('fuel','mean')).reset_index()
fig, ax = plt.subplots(figsize=(6.2, 4.2), dpi=300)
sc = ax.scatter(g.ib, g.lf, c=g.fu, cmap='YlOrBr', s=70, edgecolor='#333333', linewidth=.6, vmin=0, vmax=100)
for r in g.itertuples():
    ax.annotate(r.iso3, (r.ib, r.lf), textcoords='offset points', xytext=(5, 4), fontsize=7.5, color='#333333')
z = np.polyfit(g.ib, g.lf, 1)
xs = np.linspace(g.ib.min(), g.ib.max(), 50)
ax.plot(xs, np.polyval(z, xs), color='#1F4E79', lw=1.3, ls='--',
        label=f'linear fit (slope = {z[0]:.3f})')
cb = fig.colorbar(sc, ax=ax, pad=.02); cb.set_label('Fuel exports (% of merchandise exports)', fontsize=8)
cb.ax.tick_params(labelsize=7)
ax.set_xlabel('Islamic banking market share, % of domestic banking assets (country mean)')
ax.set_ylabel('ln(food exports, US$), country mean')
ax.set_title('Islamic banking market share and halal food\nexport capacity, 23 OIC economies', fontsize=10)
ax.legend(frameon=False, fontsize=8, loc='lower right')
ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig('output/fig2_scatter.png'); plt.close(fig)

# ---- Figure 3: HFIM diagram ----
fig, ax = plt.subplots(figsize=(6.6, 4.4), dpi=300)
ax.set_xlim(0, 10); ax.set_ylim(1.0, 10.1); ax.axis('off')
layers = [
    ('Layer 1 — Chain', 'Finance the certified chain, not the isolated firm\nSalam · Istisna’ · Musyarakah mutanaqisah · anchor-buyer facilities', '#1F4E79'),
    ('Layer 2 — Data', 'Certification data as a credit-scoring input\nHalal registry ↔ bank scoring engine interoperability', '#2E6DA4'),
    ('Layer 3 — Digital', 'Distribute through platforms, not branches\nEmbedded finance APIs · e-KYC · QR settlement histories', '#5B8FC7'),
    ('Layer 4 — Social finance', 'Convert unbankable applicants into bankable ones\nCash waqf · CWLS · zakat-funded first-loss guarantees', '#93B4DA'),
]
for i, (title, body, col) in enumerate(layers):
    y = 9.0 - i*1.8
    ax.add_patch(FancyBboxPatch((1.6, y-1.35), 6.6, 1.5, boxstyle='round,pad=0.06,rounding_size=0.12',
                                facecolor=col, edgecolor='none', alpha=.92))
    ax.text(1.85, y-.28, title, fontsize=9.5, color='white', fontweight='bold', va='top')
    ax.text(1.85, y-.62, body, fontsize=7.6, color='white', va='top', linespacing=1.35)
ax.add_patch(FancyBboxPatch((0.15, 2.15), 1.25, 7.0, boxstyle='round,pad=0.06,rounding_size=0.12',
                            facecolor='#E8EEF6', edgecolor='#1F4E79', linewidth=.8))
ax.text(0.78, 5.65, 'Governance interface\ncertification authority ·\nShariah board ·\nbanking regulator', fontsize=7.4,
        rotation=90, ha='center', va='center', color='#1F4E79', linespacing=1.5)
ax.add_patch(FancyBboxPatch((8.45, 2.15), 1.4, 7.0, boxstyle='round,pad=0.06,rounding_size=0.12',
                            facecolor='#F5EFE3', edgecolor='#8A6D3B', linewidth=.8))
ax.text(9.15, 5.65, 'Monitoring indicators\nhalal financing ratio ·\ncertification-to-financing\nconversion rate ·\nchain coverage ·\nblended leverage', fontsize=7.2,
        rotation=90, ha='center', va='center', color='#8A6D3B', linespacing=1.5)
ax.text(5.0, 9.62, 'The Halal-Financing Integration Model (HFIM)', fontsize=11, ha='center', fontweight='bold', color='#1F4E79')
ax.text(5.0, 1.35, 'Each layer addresses one market failure identified in the empirical analysis;\nthe bank moves from bilateral counterparty to ecosystem infrastructure node.',
        fontsize=7.4, ha='center', color='#555555', linespacing=1.4)
fig.tight_layout(); fig.savefig('output/fig3_hfim.png'); plt.close(fig)
print('figures written')
