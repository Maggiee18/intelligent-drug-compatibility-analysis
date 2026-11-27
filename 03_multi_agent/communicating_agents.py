"""Improvement: communicating agents. The expression agent reports the phenotype; the CNV and
methylation agents send messages saying whether their change can EXPLAIN that expression change
(dosage: CNV and expression move together; silencing: methylation and expression move opposite).
Explained changes gain weight. Mutation adds independent support. DepMap stays held out."""
import pandas as pd, numpy as np, json
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
U=pd.read_csv('MultiAgent_Gene_Priority_1115.csv')
raw=pd.read_csv('/home/claude/x/res/results/BRCA_integrated_multiomics_1115_genes.csv')[['Gene_Symbol','Expression_adj_pvalue','CNV_adj_pvalue','Methylation_adj_pvalue','Expression_Significant','CNV_Significant','Methylation_Significant']]
U=U.merge(raw,on='Gene_Symbol')
rng=np.random.default_rng(2026)
E_s,C_s,M_s,Mu_s=U.Expression_Agent_Score,U.CNV_Agent_Score,U.Methylation_Agent_Score,U.Mutation_Agent_Score
ex=np.sign(U.Expression_logFC); cn=np.sign(U.CNV_logFC); me=np.sign(U.Methylation_logFC)
# messages
U['Msg_CNV_dosage']=np.where(cn==ex,C_s,0.0)            # CNV explains expression
U['Msg_Meth_silencing']=np.where(me==-ex,M_s,0.0)       # methylation explains expression
U['Explained_Fraction']=((cn==ex)&U.CNV_Significant).astype(int)+((me==-ex)&U.Methylation_Significant).astype(int)
# round 2: expression agent re-scores with what it heard
U['P7_Score']=E_s*(1+U.Msg_CNV_dosage+U.Msg_Meth_silencing)/3+0.1*Mu_s
U['P7_Oncogenic']=np.where(ex>0,U.P7_Score,0)               # explained overexpression only
U['P7_Rank']=U.P7_Score.rank(ascending=False,method='first'); U['P7_Onc_Rank']=U.P7_Oncogenic.rank(ascending=False,method='first')
ev=U[U.DepMap_Median_Chronos.notna()].copy(); ev['Dep']=-ev.DepMap_Median_Chronos; ev['Dependent']=ev.DepMap_Median_Chronos<=-0.5
def evalc(col):
    x=ev[col].values; r=stats.spearmanr(x,ev.Dep).statistic
    null=np.array([stats.spearmanr(rng.permutation(x),ev.Dep).statistic for _ in range(5000)])
    o=ev.sort_values(col,ascending=False)
    return round(r,3),round((np.sum(null>=r)+1)/5001,4),int(o.head(20).Dependent.sum())
out={'P7 Communicating agents':evalc('P7_Score'),'P7 Oncogenic explained':evalc('P7_Oncogenic'),'Expression agent alone':evalc('Expression_Agent_Score')}
# within explained genes: does explanation itself relate to dependency?
g=ev.groupby('Explained_Fraction').agg(N=('Gene_Symbol','size'),Median_Chronos=('DepMap_Median_Chronos','median')).round(3)
mw=stats.mannwhitneyu(ev[ev.Explained_Fraction>=1].Dep,ev[ev.Explained_Fraction==0].Dep,alternative='greater').pvalue
top=U.sort_values('P7_Score',ascending=False).head(20)[['Gene_Symbol','P7_Score','Explained_Fraction','Expression_logFC','CNV_logFC','Methylation_logFC','DepMap_Median_Chronos']].round(3)
topo=U.sort_values('P7_Oncogenic',ascending=False).head(15)[['Gene_Symbol','P7_Oncogenic','Explained_Fraction','DepMap_Median_Chronos']].round(3)
U.to_csv('CommunicatingAgents_Gene_Priority_1115.csv',index=False)
print(json.dumps(out,indent=1)); print(g); print('MW explained>=1 vs 0 p=',round(mw,4)); print(top.to_string()); print(topo.to_string())
print('overlap top50 with meta',len(set(U.nsmallest(50,'P7_Rank').Gene_Symbol)&set(U.nsmallest(50,'Final_Priority_Rank').Gene_Symbol)))
print('explained counts all', U.Explained_Fraction.value_counts().to_dict())
json.dump({'eval':out,'mw':mw},open('communicating_results.json','w'))
