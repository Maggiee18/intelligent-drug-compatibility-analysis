"""
Multi-agent gene prioritisation for TCGA BRCA.
Each omics layer is an autonomous agent that scores genes from its own evidence,
casts votes, and declares a direction. Five consensus protocols combine the agents.
DepMap dependency is held out and used only for evaluation.
"""
import pandas as pd, numpy as np, json
from scipy import stats
from scipy.stats import beta
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R='/home/claude/x/res/results/'; O='/home/claude/agents/'
rng=np.random.default_rng(2026); NP=10000; K=150
U=pd.read_csv(R+'BRCA_integrated_multiomics_1115_genes.csv')
dep=pd.read_csv(R+'BRCA_Step6_Common1115_Method_Comparison.csv')[['Gene_Symbol','Integrated_Equal_Score','Integrated_Equal_Rank','DepMap_Median_Chronos']]
U=U.merge(dep,on='Gene_Symbol',how='left'); N=len(U)
pct=lambda v: pd.Series(v).rank(pct=True).values

class OmicsAgent:
    """An agent sees only its own layer. It scores, votes and states a direction."""
    def __init__(s,name,effect=None,padj=None,sig=None,oncogenic_sign=+1,freq=None):
        s.name,s.effect,s.padj,s.sig,s.sign,s.freq=name,effect,padj,sig,oncogenic_sign,freq
    def score(s,df):
        if s.freq: return pct(df[s.freq])
        strength=0.5*pct(df[s.effect].abs())+0.5*pct(-np.log10(df[s.padj].clip(lower=1e-300)))
        return np.where(df[s.sig],strength,strength*0.5)   # non-significant evidence is down-weighted, not discarded
    def direction(s,df):
        if s.freq: return np.zeros(len(df))      # mutation agent is direction neutral
        return np.sign(df[s.effect].values)*s.sign  # +1 = oncogenic-consistent, -1 = suppressor-consistent
    def vote(s,sc,k=K):
        v=np.zeros(len(sc),bool); v[np.argsort(-sc)[:k]]=True; return v

agents=[OmicsAgent('Expression','Expression_logFC','Expression_adj_pvalue','Expression_Significant',+1),
        OmicsAgent('Methylation','Methylation_logFC','Methylation_adj_pvalue','Methylation_Significant',-1),  # hypomethylation is oncogenic-consistent
        OmicsAgent('CNV','CNV_logFC','CNV_adj_pvalue','CNV_Significant',+1),
        OmicsAgent('Mutation',freq='Mutation_Frequency_Percent')]
S=np.column_stack([a.score(U) for a in agents]); Dn=np.column_stack([a.direction(U) for a in agents]); V=np.column_stack([a.vote(S[:,i]) for i,a in enumerate(agents)])
names=[a.name for a in agents]
for i,n in enumerate(names): U[f'{n}_Agent_Score']=S[:,i]; U[f'{n}_Agent_Vote']=V[:,i]
# agent agreement matrix
agree=pd.DataFrame([[stats.spearmanr(S[:,i],S[:,j]).statistic for j in range(4)] for i in range(4)],index=names,columns=names).round(3)

# ---- Protocol 1: majority vote ----
U['P1_Votes']=V.sum(1); U['P1_Score']=U.P1_Votes+S.mean(1)/10
# ---- Protocol 2: Borda count ----
ranks=np.column_stack([pd.Series(S[:,i]).rank(ascending=False).values for i in range(4)])
U['P2_Score']=(N-ranks).sum(1)
# ---- Protocol 3: Robust Rank Aggregation (Kolde et al. 2012) ----
def rho(r):
    r=np.sort(r); n=len(r); p=np.array([beta.cdf(r[k],k+1,n-k) for k in range(n)])
    return min(1,p.min()*n)
nr=ranks/N; U['P3_RRA_p']=[rho(row) for row in nr]; U['P3_Score']=-np.log10(U.P3_RRA_p)
# ---- Protocol 4: trust-weighted consensus (agents learn weights from peer agreement) ----
w=np.full(4,0.25); hist=[w.copy()]
for it in range(200):
    new=[]
    for i in range(4):
        others=[j for j in range(4) if j!=i]; peer=S[:,others]@(w[others]/w[others].sum())
        new.append(max(stats.spearmanr(S[:,i],peer).statistic,0.01))
    new=np.array(new)/sum(new); new=0.5*w+0.5*new; hist.append(new)
    if np.abs(new-w).max()<1e-6: w=new; break
    w=new
U['P4_Score']=S@w
# ---- Protocol 5: direction-aware coalitions ----
onc=np.where(Dn>0,S,0.0); onc[:,3]=S[:,3]      # mutation supports both coalitions
sup=np.where(Dn<0,S,0.0); sup[:,3]=S[:,3]
U['Oncogenic_Coalition']=onc.mean(1); U['Suppressor_Coalition']=sup.mean(1)
U['P5_Score']=np.maximum(U.Oncogenic_Coalition,U.Suppressor_Coalition)
U['P6_Score']=U.Oncogenic_Coalition*(1+(Dn>0).sum(1))/4
U['P5_Role']=np.where(U.Oncogenic_Coalition>=U.Suppressor_Coalition,'Oncogenic-like','Suppressor-like')
U['Agreeing_Direction_Agents']=np.maximum((Dn>0).sum(1),(Dn<0).sum(1))

protocols={'P1 Majority vote':'P1_Score','P2 Borda count':'P2_Score','P3 Robust rank aggregation':'P3_Score','P4 Trust-weighted consensus':'P4_Score','P5 Direction-aware coalitions':'P5_Score','P6 Oncogenic coalition':'P6_Score','Baseline: original integrated score':'Integrated_Equal_Score'}
for p,c in protocols.items(): U[c+'_Rank']=U[c].rank(ascending=False,method='first')
# ---- Final multi-agent priority: meta-consensus across the five protocols ----
pcols=[c for p,c in protocols.items() if p[:2] in ('P1','P2','P3','P4','P5')]
U['Protocols_Top50']=sum((U[c+'_Rank']<=50).astype(int) for c in pcols)
U['Meta_Rank_Mean']=np.mean([U[c+'_Rank'] for c in pcols],axis=0)
U['Final_Priority_Rank']=U.sort_values(['Protocols_Top50','Meta_Rank_Mean'],ascending=[False,True]).reset_index().index.to_series().pipe(lambda s: pd.Series(np.arange(1,N+1),index=U.sort_values(['Protocols_Top50','Meta_Rank_Mean'],ascending=[False,True]).index))
U=U.sort_values('Final_Priority_Rank')
# ---- held-out DepMap evaluation (never used above) ----
ev=U[U.DepMap_Median_Chronos.notna()].copy(); ev['Dep']=-ev.DepMap_Median_Chronos; ev['Dependent']=ev.DepMap_Median_Chronos<=-0.5
rows=[]
for p,c in list(protocols.items())+[('Final meta-consensus','Final_Priority_Rank')]:
    x=ev[c].values*(-1 if c=='Final_Priority_Rank' else 1)
    r=stats.spearmanr(x,ev.Dep).statistic
    null=np.array([stats.spearmanr(rng.permutation(x),ev.Dep).statistic for _ in range(2000)])
    pv=(np.sum(null>=r)+1)/2001   # one sided: higher priority -> more dependent
    order=ev.assign(_x=x).sort_values('_x',ascending=False)
    rows.append([p,len(ev),round(r,3),round(pv,4),int(order.head(20).Dependent.sum()),int(order.head(50).Dependent.sum())])
evaluation=pd.DataFrame(rows,columns=['Protocol','Genes','Spearman_vs_dependency','Permutation_p_one_sided','Dependent_in_top20','Dependent_in_top50'])
# overlap with original ranking
top_final=set(U.head(50).Gene_Symbol); top_orig=set(U.nsmallest(50,'Integrated_Equal_Rank').Gene_Symbol)
cols=['Final_Priority_Rank','Gene_Symbol','Protocols_Top50','P1_Votes','P5_Role','Agreeing_Direction_Agents','Expression_logFC','Methylation_logFC','CNV_logFC','Mutated_Patients','Integrated_Equal_Rank','DepMap_Median_Chronos']
U[cols+[f'{n}_Agent_Score' for n in names]+[c for c in U.columns if c.startswith('P') and c.endswith('_Score')]].to_csv(O+'MultiAgent_Gene_Priority_1115.csv',index=False)
evaluation.to_csv(O+'MultiAgent_DepMap_Evaluation.csv',index=False)
cand=U[U.DepMap_Median_Chronos.notna()].head(20)[cols]
cand.to_csv(O+'MultiAgent_Top20_Candidates_With_DepMap.csv',index=False)
res={'agent_weights':dict(zip(names,np.round(w,3))),'weight_iterations':len(hist)-1,'agreement':agree.to_dict(),
     'top20_oncogenic':U.sort_values('P6_Score',ascending=False).head(20)[['Gene_Symbol','P6_Score','Agreeing_Direction_Agents','DepMap_Median_Chronos']].round(3).values.tolist(),'top20_final':U.head(20)[['Final_Priority_Rank','Gene_Symbol','Protocols_Top50','P1_Votes','P5_Role','Integrated_Equal_Rank']].values.tolist(),
     'overlap_top50_with_original':len(top_final&top_orig),'evaluation':evaluation.values.tolist(),
     'votes_distribution':U.P1_Votes.value_counts().sort_index().to_dict(),'role_counts_top50':U.head(50).P5_Role.value_counts().to_dict(),
     'candidates_top20':cand[['Final_Priority_Rank','Gene_Symbol','P5_Role','DepMap_Median_Chronos']].values.tolist()}
json.dump(res,open(O+'results.json','w'),indent=1,default=str); print(json.dumps(res,indent=1,default=str)); print(agree)
# ---- figures ----
plt.rcParams.update({'font.size':9,'font.family':'serif'})
fig,ax=plt.subplots(1,2,figsize=(7.2,3.0))
im=ax[0].imshow(agree.values,cmap='RdPu',vmin=0,vmax=1); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(names,rotation=30); ax[0].set_yticks(range(4)); ax[0].set_yticklabels(names)
for i in range(4):
  for j in range(4): ax[0].text(j,i,f'{agree.values[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if agree.values[i,j]>0.6 else 'black')
ax[0].set_title('(a) Agreement between agents',fontsize=9)
H=np.array(hist)[:31]
for i,n in enumerate(names): ax[1].plot(H[:,i],label=n,marker='o',ms=3)
ax[1].set_xlabel('Consensus round'); ax[1].set_ylabel('Trust weight'); ax[1].legend(fontsize=7); ax[1].set_title('(b) Trust weights learned by the agents',fontsize=9)
plt.tight_layout(); plt.savefig(O+'Fig_Agents_Agreement_Trust.png',dpi=300)
fig,ax=plt.subplots(figsize=(7.0,3.0))
e=evaluation; cl=['#c2185b' if v<0.05 else '#bfa3b4' for v in e.Permutation_p_one_sided]
ax.barh(e.Protocol[::-1],e.Spearman_vs_dependency[::-1],color=cl[::-1]); ax.axvline(0,color='k',lw=0.6)
for i,(r,pv) in enumerate(zip(e.Spearman_vs_dependency[::-1],e.Permutation_p_one_sided[::-1])): ax.text(0.004,i,f'ρ={r:.3f}, p={pv:.2f}',va='center',ha='left',fontsize=7)
ax.set_xlim(-0.12,0.07); ax.set_xlabel('Spearman ρ with DepMap dependency (156 held-out genes)'); ax.set_title('Which consensus protocol finds genes cancer cells need?',fontsize=9)
plt.tight_layout(); plt.savefig(O+'Fig_Protocols_DepMap.png',dpi=300)
