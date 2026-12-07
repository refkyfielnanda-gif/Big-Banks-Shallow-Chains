"""07_figures_rev.py - Figures 1-3 of the revised manuscript (JIMA-09-2026-0766, first revision).

Run from the repository root:  python code/07_figures_rev.py
Reads data/panel.csv; writes fig/fig1_scatter.png, fig/fig2_marginal_effects_rev.png and fig/fig3_hfim_rev.png.
Figure 2 uses t(G-1) critical values (G = 23) for the 95 and 90 per cent bands.
"""
import os
os.makedirs('fig', exist_ok=True)
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, statsmodels.formula.api as smf
from matplotlib.patches import FancyBboxPatch
from scipy import stats as st
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,'axes.edgecolor':'#444444','axes.linewidth':.8})
df=pd.read_csv('data/panel.csv'); core=['lnfoodx','ibshare','lngdppc','lngdp','fuel','agri','infl']
d=df.dropna(subset=core).copy(); d['year']=d.year.astype(int)
d['ib_c']=d.ibshare-d.ibshare.mean(); d['fuel_c']=d.fuel-d.fuel.mean(); d['ibXfuel']=d.ib_c*d.fuel_c
m=smf.ols('lnfoodx ~ ib_c + fuel_c + ibXfuel + lngdppc + lngdp + agri + infl + C(year)',data=d).fit(cov_type='cluster',cov_kwds={'groups':d.iso3})
V,b,fbar=m.cov_params(),m.params,d.fuel.mean(); G=d.iso3.nunique()
t95=st.t.ppf(.975,G-1); t90=st.t.ppf(.95,G-1)
grid=np.linspace(0,96.04,400); c=grid-fbar
eff=b['ib_c']+b['ibXfuel']*c
se=np.sqrt(V.loc['ib_c','ib_c']+c*c*V.loc['ibXfuel','ibXfuel']+2*c*V.loc['ib_c','ibXfuel'])
z0=fbar-b['ib_c']/b['ibXfuel']
fig,ax=plt.subplots(figsize=(6.2,3.6),dpi=300)
ax.fill_between(grid,eff-t95*se,eff+t95*se,color='#9BB7D4',alpha=.45,label='95% confidence interval, t(22)')
ax.plot(grid,eff-t90*se,color='#5B7FA8',lw=.8,ls='--',label='90% confidence interval, t(22)')
ax.plot(grid,eff+t90*se,color='#5B7FA8',lw=.8,ls='--')
ax.plot(grid,eff,color='#1F4E79',lw=1.8,label='Marginal effect of Islamic banking market share')
ax.axhline(0,color='#A0A0A0',lw=.9,ls='-')
ax.axvline(z0,color='#8A6D3B',lw=.9,ls=':')
ax.text(z0+1.2,-0.045,f'zero crossing ≈ {z0:.1f}%\n(95% CI 22–81%)',fontsize=7,color='#8A6D3B',va='top')
ylo=ax.get_ylim()[0]
ax.plot(d.fuel,np.full(len(d),ylo),'|',color='#666666',ms=5,alpha=.6)
ax.set_xlabel('Fuel exports (% of merchandise exports)'); ax.set_ylabel('Effect on ln(food exports)'); ax.set_ylim(-0.08,0.13)
ax.legend(frameon=False,fontsize=7.2,loc='upper right',bbox_to_anchor=(1.0,1.02)); ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig('fig/fig2_marginal_effects_rev.png'); plt.close(fig)

g=d.groupby('iso3').agg(ib=('ibshare','mean'),lf=('lnfoodx','mean'),fu=('fuel','mean')).reset_index()
fig,ax=plt.subplots(figsize=(6.2,4.2),dpi=300)
sc=ax.scatter(g.ib,g.lf,c=g.fu,cmap='YlOrBr',s=70,edgecolor='#333333',linewidth=.6,vmin=0,vmax=100)
off={'MAR':(-15,7),'EGY':(5,5),'KAZ':(-26,-3),'JOR':(3,7),'BHR':(6,-10),'NGA':(-25,-3),'TUN':(5,5),'SEN':(6,-3),'OMN':(-10,8),'SAU':(-8,8)}
for r in g.itertuples():
    ax.annotate(r.iso3,(r.ib,r.lf),textcoords='offset points',xytext=off.get(r.iso3,(5,4)),fontsize=7.5,color='#333333')
z=np.polyfit(g.ib,g.lf,1); xs=np.linspace(g.ib.min(),g.ib.max(),50)
ax.plot(xs,np.polyval(z,xs),color='#1F4E79',lw=1.3,ls='--',label=f'linear fit (slope = {z[0]:.3f})')
cb=fig.colorbar(sc,ax=ax,pad=.02); cb.set_label('Fuel exports (% of merchandise exports)',fontsize=8); cb.ax.tick_params(labelsize=7)
ax.set_xlabel('Islamic banking market share, % of domestic banking assets (country mean)')
ax.set_ylabel('ln(food exports, US$), country mean'); ax.set_xlim(-5,78)
ax.legend(frameon=False,fontsize=8,loc='upper right'); ax.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig('fig/fig1_scatter.png'); plt.close(fig)

fig,ax=plt.subplots(figsize=(6.6,4.9),dpi=300)
ax.set_xlim(0,10); ax.set_ylim(0.2,10.1); ax.axis('off')
layers=[('Layer 1 — Chain','Finance the certified chain, not the isolated firm\nSalam · Istisna’ · Musyarakah mutanaqisah · anchor-buyer facilities','Responds to: collateral gap','#1F4E79'),
 ('Layer 2 — Data','Certification data as a credit-scoring input\nHalal registry ↔ bank scoring engine interoperability','Responds to: information gap','#2E6DA4'),
 ('Layer 3 — Digital','Distribute through platforms, not branches\nEmbedded finance APIs · e-KYC · QR settlement histories','Responds to: unit-cost gap','#5B8FC7'),
 ('Layer 4 — Social finance','Make unbankable applicants bankable, within Shariah limits\nZakat grants for certification · waqf-return guarantee funds · qard hasan','Responds to: fixed-cost gap','#7FA6D3')]
for i,(t,body,resp,col) in enumerate(layers):
    y=9.0-i*1.95
    ax.add_patch(FancyBboxPatch((1.6,y-1.6),6.6,1.72,boxstyle='round,pad=0.06,rounding_size=0.12',facecolor=col,edgecolor='none',alpha=.95))
    ax.text(1.85,y-.25,t,fontsize=9.5,color='white',fontweight='bold',va='top')
    ax.text(1.85,y-.6,body,fontsize=7.5,color='white',va='top',linespacing=1.35)
    ax.text(1.85,y-1.3,resp,fontsize=7.2,color='white',va='top',style='italic')
ax.add_patch(FancyBboxPatch((0.15,1.75),1.25,7.4,boxstyle='round,pad=0.06,rounding_size=0.12',facecolor='#E8EEF6',edgecolor='#1F4E79',linewidth=.8))
ax.text(0.78,5.45,'Governance interface\ncertification authority ·\nShariah board ·\nbanking regulator',fontsize=7.4,rotation=90,ha='center',va='center',color='#1F4E79',linespacing=1.5)
ax.add_patch(FancyBboxPatch((8.45,1.75),1.4,7.4,boxstyle='round,pad=0.06,rounding_size=0.12',facecolor='#F5EFE3',edgecolor='#8A6D3B',linewidth=.8))
ax.text(9.15,5.45,'Monitoring indicators\nhalal financing ratio ·\ncertification-to-financing\nconversion rate ·\nchain coverage ·\nblended leverage',fontsize=7.2,rotation=90,ha='center',va='center',color='#8A6D3B',linespacing=1.5)
ax.text(5.0,9.62,'The Halal-Financing Integration Model (HFIM)',fontsize=11,ha='center',fontweight='bold',color='#1F4E79')
ax.text(5.0,0.85,'A conceptual proposal derived from the empirical diagnosis; it is not tested in this study.\nThe bank moves from bilateral counterparty to ecosystem infrastructure node.',fontsize=7.4,ha='center',color='#555555',linespacing=1.4)
fig.tight_layout(); fig.savefig('fig/fig3_hfim_rev.png'); plt.close(fig)
print('ok', z0)
