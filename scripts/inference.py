"""Full-covariance delta method, no smoothing, independent Python implementation."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2
P=['O','C','E','A','N']; Y=['ASD_early','ASD_late']; outcomes=['Early','Late','Late_minus_early']; G=['IQ','EA']

def adjust(p, method='holm'):
    p=np.asarray(p,float); order=np.argsort(p); n=len(p); a=p[order]
    if method=='holm': a=np.maximum.accumulate(a*np.arange(n,0,-1))
    elif method=='BH': a=np.minimum.accumulate((a*n/np.arange(1,n+1))[::-1])[::-1]
    else: raise ValueError(method)
    result=np.empty(n); result[order]=np.minimum(a,1); return result

class Covariance:
    def __init__(self,S,V):
        self.ids=list(S.index); assert self.ids==list(S.columns) and len(set(self.ids))==len(self.ids)
        n=len(self.ids); self.pairs=[(i,j) for j in range(n) for i in range(j,n)]
        labels=[self.ids[i]+':'+self.ids[j] for i,j in self.pairs]
        assert list(V.index)==labels and list(V.columns)==labels,'V labels/order mismatch'
        self.S=S.to_numpy(float); self.V=V.to_numpy(float); self.theta=np.array([self.S[i,j] for i,j in self.pairs]); self.n=n
        for M in (self.S,self.V): assert np.isfinite(M).all() and np.allclose(M,M.T,rtol=1e-8,atol=1e-12)
        assert np.min(np.linalg.eigvalsh(self.V))>0,'Non-positive definite V'
        assert np.all(self.theta[[k for k,(i,j) in enumerate(self.pairs) if i==j]]>0)
        self.R=self.corr(self.theta)
    @classmethod
    def load(cls,p):
        return cls(pd.read_csv(p/'S.csv',index_col=0),pd.read_csv(p/'V.csv',index_col=0))
    def corr(self,x):
        M=np.zeros((self.n,self.n));
        for (i,j),v in zip(self.pairs,x): M[i,j]=M[j,i]=v
        s=np.sqrt(np.diag(M)); return pd.DataFrame(M/np.outer(s,s),index=self.ids,columns=self.ids)
    def delta(self,fn):
        a=np.asarray(fn(self.theta)); est=a.ravel(); J=[]
        for i,v in enumerate(self.theta):
            h=1e-6*max(abs(v),.01); plus=self.theta.copy(); minus=self.theta.copy(); plus[i]+=h; minus[i]-=h
            J.append((np.asarray(fn(plus)).ravel()-np.asarray(fn(minus)).ravel())/(2*h))
        J=np.array(J).T; W=J@self.V@J.T; assert np.min(np.diag(W))>=-1e-13
        return est,np.sqrt(np.maximum(np.diag(W),0)),W,J
    def rg_table(self):
        pairs=list(combinations(self.ids,2)); indices=[(self.ids.index(i),self.ids.index(j)) for i,j in pairs]
        def f(x):
            R=self.corr(x).to_numpy(); return np.array([R[i,j] for i,j in indices])
        est,se,*_=self.delta(f)
        return pd.DataFrame([(i,j,e,s) for (i,j),e,s in zip(pairs,est,se)],columns=['trait1','trait2','rg','SE'])
    def qc(self):
        k=[k for k,(i,j) in enumerate(self.pairs) if i==j]; h=np.diag(self.S); se=np.sqrt(np.diag(self.V)[k]); return pd.DataFrame(dict(trait=self.ids,h2_analysis_scale=h,SE=se,h2_Z=h/se))

def regress(R,p,y=Y):
    PP=R.loc[p,p].to_numpy(); r=R.loc[p,y].to_numpy(); beta=np.linalg.solve(PP,r); return beta,np.sum(r*beta,axis=0)

def check(c,p,y=Y):
    R=c.R.loc[p+y,p+y].to_numpy(); assert np.linalg.eigvalsh(R).min()>0,'Indefinite model correlation matrix'; assert np.linalg.cond(c.R.loc[p,p])<1000
    assert (c.qc().set_index('trait').loc[p+y,'h2_Z']>=4).all(),'Low heritability Z'

def frame(c,fn,labels):
    est,se,W,J=c.delta(fn); tab=pd.DataFrame(dict(statistic=np.repeat(labels,3),outcome=outcomes*len(labels),estimate=est,SE=se,CI_low=est-1.96*se,CI_high=est+1.96*se)); tab['P']=np.nan
    idx=tab.outcome=='Late_minus_early'; tab.loc[idx,'P']=2*norm.sf(abs(tab.loc[idx,'estimate']/tab.loc[idx,'SE'])); return tab,W,J

def add_contrast(a):
    a=np.asarray(a); return np.column_stack([a,a[:,1]-a[:,0]])

def wald(tab,W,terms,model,outcome):
    idx=np.flatnonzero(tab.statistic.isin(terms)&(tab.outcome==outcome)); assert len(idx)==len(terms); b=tab.estimate.iloc[idx].to_numpy(); U=W[np.ix_(idx,idx)]; assert np.linalg.eigvalsh(U).min()>0; q=float(b@np.linalg.solve(U,b));return dict(model=model,outcome=outcome,chisq=q,df=len(idx),P=chi2.sf(q,len(idx)))

def nested(c):
    H=['ADHD','INT' if 'INT' in c.ids else 'DEP']; models=[P,H,P+H,G,P+G,H+G,P+H+G]; check(c,models[-1]); labels=[f'M{i}:{j}' for i,p in enumerate(models) for j in p+['R2']]+['Beyond_psych:R2','Beyond_cognition:R2','Beyond_both:R2']
    def fn(x):
        R=c.corr(x); fits=[regress(R,p) for p in models]; a=[np.vstack([b,r]) for b,r in fits]; a += [np.array([fits[i][1]-fits[j][1] for i,j in [(2,1),(4,3),(6,5)]])]; return add_contrast(np.vstack(a))
    t,W,J=frame(c,fn,labels); t[['model','term']]=t.statistic.str.split(':',expand=True); idx=(t.term!='R2')&(t.outcome!='Late_minus_early'); t.loc[idx,'P']=2*norm.sf(abs(t.loc[idx,'estimate']/t.loc[idx,'SE'])); cols=['model','term','outcome','estimate','SE','CI_low','CI_high','P']; total=t[(t.term=='R2')&t.model.str.startswith('M')][cols].copy(); inc=t[t.model.str.startswith('Beyond')][cols].copy(); inc['P_Holm']=np.nan; k=inc.outcome=='Late_minus_early';inc.loc[k,'P_Holm']=adjust(inc.loc[k,'P']); beta=t[t.term.isin(P)][cols].copy(); beta['P_FDR']=np.nan; k=beta.outcome=='Late_minus_early'; beta.loc[k,'P_FDR']=adjust(beta.loc[k,'P'],'BH')
    joint=pd.DataFrame([wald(t,W,[f'{m}:{j}' for j in P],m,y) for m in ['M0','M2','M4','M6'] for y in outcomes]); joint['P_Holm']=adjust(joint.P)
    return total,inc,beta,joint

def final(c):
    H=['ADHD','INT' if 'INT' in c.ids else 'DEP']; C=H+G; full=P+C; check(c,full)
    specs={'Baseline':P,'IQ_only':P+['IQ'],'EA_only':P+['EA'],'Psych_plus_IQ':P+H+['IQ'],'Psych_plus_EA':P+H+['EA'],'Full':full}
    labels=['Unique:'+j for j in P]+['Block:'+j for j in ['All_personality','E_beyond_controls','Other_four_beyond_E','Personality_without_E']]+['Cognitive:'+j for j in ['IQ_only','EA_only','Psych_plus_IQ','Psych_plus_EA','Psych_plus_both']]+['Commonality:'+j for j in ['Personality_unique','Psych_unique','Cognition_unique','Personality_Psych','Personality_Cognition','Psych_Cognition','All_three']]+[f'Beta:{m}:{j}' for m in specs for j in P]+['Total:Full_R2']
    def fn(x):
        R=c.corr(x); r=lambda p:regress(R,p)[1]; a,b,g,ab,ag,bg,abg=[r(p) for p in [P,H,G,P+H,P+G,H+G,full]]
        unique=[abg-r([i for i in full if i!=j]) for j in P]; without=r([i for i in full if i!='E']); e=r(C+['E']); blocks=[abg-bg,e-bg,abg-e,without-bg]; cog=[r(P+q)-r(q) for q in [['IQ'],['EA'],H+['IQ'],H+['EA'],C]]
        common=np.array([abg-bg,abg-ag,abg-ab,ag+bg-g-abg,ab+bg-b-abg,ab+ag-a-abg,a+b+g-ab-ag-bg+abg]); assert np.allclose(common.sum(axis=0),abg,atol=1e-8,rtol=0)
        return add_contrast(np.vstack([unique,blocks,cog,common,*[regress(R,p)[0][:5] for p in specs.values()],abg]))
    t,W,J=frame(c,fn,labels); t['family']=t.statistic.str.split(':').str[0]; t['P_Holm']=np.nan
    for fam in t.family.unique():
        k=(t.family==fam)&(t.outcome=='Late_minus_early'); t.loc[k,'P_Holm']=adjust(t.loc[k,'P'])
    rows=[]
    for y in outcomes:
        for m,terms in [('All_five',P),('Other_four',[j for j in P if j!='E'])]: rows.append(wald(t,W,['Beta:Full:'+j for j in terms],m,y))
    joint=pd.DataFrame(rows).rename(columns={'model':'block'});joint['P_Holm']=adjust(joint.P)
    return t,joint,W,J

def baseline(c):
    check(c,P); labels=P+['R2']
    def fn(x):
        b,r=regress(c.corr(x),P);return add_contrast(np.vstack([b,r]))
    t,W,J=frame(c,fn,labels); joint=wald(t,W,P,'Baseline','Late_minus_early'); j=t[(t.statistic=='R2')&(t.outcome=='Late_minus_early')].iloc[0]; joint['P_R2_Holm'],joint['P_Holm']=adjust([j.P,joint['P']]); return t,pd.DataFrame([joint])
