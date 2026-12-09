#!/usr/bin/env python3
"""Generate equivalent manuscript layouts and supplementary figures from tidy TSVs.
The exact PNGs extracted from the Word manuscript are preserved separately.
"""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]
P=['O','C','E','A','N']; names=['Openness','Conscientiousness','Extraversion','Agreeableness','Neuroticism']; ys=['Early','Late']; colors=['#356D8E','#C47B48']; models=['M0','M2','M4','M6']; norm=TwoSlopeNorm(vmin=-.55,vcenter=0,vmax=.55)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.bbox':'tight'})
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--tables',type=Path,default=ROOT/'tables/supplementary');p.add_argument('--out',type=Path,default=ROOT/'build/figures');p.add_argument('--supplement-only',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    def load(n):return pd.read_csv(next(a.tables.glob(f'Table_S{n:02d}_*.tsv')),sep='\t')
    def save(fig,n):
        for ext in ['png','svg']:fig.savefig(a.out/f'{n}.{ext}',dpi=450)
        plt.close(fig)
    b=load(9);u=load(11);rg=load(8);ch=load(10);m=b[b.specification=='pairwise']; um=u[u.specification=='pairwise'];rm=rg[rg.specification=='pairwise'];cm=ch[ch.specification=='pairwise'];
    if not a.supplement_only:
        fig,(ax,ay)=plt.subplots(1,2,figsize=(9.5,4.5),layout='constrained',gridspec_kw={'width_ratios':[1,1.2]});
        o=load(7); rr=o[o.trait2=='ASD'].set_index('trait1').loc[P,'rg']; rr=pd.concat([rr.rename('Overall'),rm[rm.outcome.isin(ys)].pivot(index='term',columns='outcome',values='estimate').loc[P,ys]],axis=1)
        for i,t in enumerate(P):
            for j,v in enumerate(rr.loc[t]):
                ax.scatter(j,i,s=abs(v)*1800,color=colors[0] if v<0 else colors[1],alpha=.85);ax.text(j,i,f'{v:.2f}',ha='center',va='center',color='white' if abs(v)>.12 else '#333333',fontsize=8)
        ax.set(xticks=range(3),xticklabels=['Overall ASD','Earlier','Later'],yticks=range(5),yticklabels=names,xlim=(-.5,2.5),ylim=(4.6,-.6),title='A  Genetic correlations');ax.tick_params(length=0);ax.spines[['left','bottom']].set_visible(False)
        for j,y in enumerate(ys):
            t=m[(m.model=='M0')&(m.outcome==y)].set_index('term').loc[P];ay.errorbar(t.estimate,np.arange(5)+(-.12 if j==0 else .12),xerr=[t.estimate-t.CI_low,t.CI_high-t.estimate],fmt='o',color=colors[j],capsize=2,label=y)
        ay.axvline(0,color='gray',ls='--',lw=.8);ay.set(yticks=range(5),yticklabels=names,ylim=(4.6,-.6),xlabel='Standardised genetic regression coefficient',title='B  Multivariable genetic associations');ay.legend(loc='lower right',frameon=False);save(fig,'Figure_1')
        fig,axs=plt.subplots(2,2,figsize=(9.4,7),layout='constrained',gridspec_kw={'width_ratios':[1,1.3]});
        for i,y in enumerate(ys):
            a1,a2=axs[i]; k=m[m.outcome==y].pivot(index='term',columns='model',values='estimate').loc[P,models]; im=a1.imshow(k,cmap='RdBu_r',norm=norm,aspect='auto');a1.set(xticks=range(4),xticklabels=models,yticks=range(5),yticklabels=names,title=('A  ' if i==0 else '')+y+' factor: coefficients');
            for ii,t in enumerate(P):
                for jj,mo in enumerate(models):
                    val=k.loc[t,mo];sig=mo!='M0' and bool((cm[(cm.term==t)&(cm.outcome==y)&(cm.model==mo+'-M0')].P_Holm<.05).any());a1.text(jj,ii,f'{val:.2f}'+('*' if sig else ''),ha='center',va='center',color='white' if abs(val)>.32 else '#222222')
            for j,mo in enumerate(['M0','M6']):
                t=um[(um.model==mo)&(um.outcome==y)].set_index('term').loc[P]; x=np.arange(5)+(-.18 if j==0 else .18);a2.bar(x,t.estimate*100,.34,yerr=[(t.estimate-t.CI_low)*100,(t.CI_high-t.estimate)*100],color=['#A6B4BE','#356D8E'][j],capsize=2,label=mo)
            a2.set(xticks=range(5),xticklabels=P,ylim=(-4,30),ylabel='Unique genetic R² (%)',title=('B  ' if i==0 else '')+y+' factor: unique contributions');a2.axhline(0,color='gray',lw=.6);a2.legend(frameon=False)
        fig.colorbar(im,ax=axs[:,0],shrink=.8,label='Standardised coefficient');save(fig,'Figure_2')
    # Complete unique estimates across all four models, by outcome and specification.
    fig,axs=plt.subplots(3,2,figsize=(8,9),layout='constrained'); vmax=u[u.outcome.isin(ys)].estimate.max()*100
    for i,sp in enumerate(['pairwise','common','depression']):
        for j,y in enumerate(ys):
            ax=axs[i,j];d=u[(u.specification==sp)&(u.outcome==y)].pivot(index='term',columns='model',values='estimate').loc[P,models]*100;im=ax.imshow(d,cmap='Blues',vmin=0,vmax=vmax,aspect='auto');ax.set(xticks=range(4),xticklabels=models,yticks=range(5),yticklabels=P,title=f'{sp.capitalize()} · {y}');
            for x in range(4):
                for k in range(5):ax.text(x,k,f'{d.iloc[k,x]:.2f}',ha='center',va='center',color='white' if d.iloc[k,x]>.6*vmax else '#111111')
    fig.colorbar(im,ax=axs,label='Unique genetic R² (%)',shrink=.75);save(fig,'Figure_S1_unique_contributions')
    # Formal signed contrasts (pointwise CIs and Holm evidence).
    fig,axs=plt.subplots(1,3,figsize=(12,6),layout='constrained',sharex=True,sharey=True);contrast=b[b.outcome=='Late_minus_early'];
    for ax,sp in zip(axs,['pairwise','common','depression']):
        d=contrast[contrast.specification==sp].set_index(['term','model']).loc[pd.MultiIndex.from_product([P,models])].reset_index();pos=np.arange(len(d));
        for j,row in enumerate(d.itertuples()):ax.errorbar(row.estimate,j,xerr=[[row.estimate-row.CI_low],[row.CI_high-row.estimate]],fmt='o',ms=3,capsize=2,color='#356D8E' if row.P_Holm<.05 else '#8B949A')
        ax.axvline(0,color='gray',ls='--');ax.set(title=sp.capitalize(),xlabel='Later − earlier coefficient',yticks=pos,yticklabels=[f'{t} · {m}' for t,m in zip(d.term,d.model)]);ax.grid(axis='x',alpha=.15)
    axs[0].invert_yaxis();save(fig,'Figure_S2_coefficient_contrasts')
if __name__=='__main__':main()
