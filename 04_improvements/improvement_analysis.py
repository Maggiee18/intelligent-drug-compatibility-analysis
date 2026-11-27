import pandas as pd, numpy as np
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rng=np.random.default_rng(2026); R='res/results/'; O='improve/'
NP=10000
out={}
# ---------- 1. PRISM-based V expansion ----------
d=pd.read_csv(R+'BRCA_Step4_Final_Drug_Level_Composite_and_Coverage.csv')
pm=pd.read_csv('prism_matched_drugs.csv')[['Drug_ChEMBL_ID','name','broad_id','dose','screen_id','n','med','V_PRISM']]
d=d.merge(pm,on='Drug_ChEMBL_ID',how='left')
d['V_source']=np.where(d.V_Drug.notna(),'Reviewed',np.where(d.V_PRISM.notna()&d.A_Drug.notna(),'PRISM',None))
d['V_aug']=d.V_Drug.fillna(d.V_PRISM.where(d.A_Drug.notna()))
d['D_aug']=0.5*d.T_Drug+0.25*d.A_Drug+0.25*d.V_aug
d['D_prism']=0.5*d.T_Drug+0.25*d.A_Drug+0.25*d.V_PRISM
out['prism_matched']=int(d.V_PRISM.notna().sum())
out['prism_matched_by_status']=d[d.V_PRISM.notna()].Evidence_Eligibility.value_counts().to_dict()
out['eligible_before']=int(d.D_Baseline.notna().sum()); out['eligible_after']=int(d.D_aug.notna().sum())
both=d[d.V_Drug.notna()&d.V_PRISM.notna()]
r=stats.spearmanr(both.V_Drug,both.V_PRISM); out['reviewedV_vs_prismV']=(len(both),round(r.statistic,3),round(r.pvalue,3))
el=d[d.D_aug.notna()].sort_values('D_aug',ascending=False).reset_index(drop=True); el['Rank_aug']=np.arange(1,len(el)+1)
base=d[d.D_Baseline.notna()].copy(); base['Rank_base']=base.D_Baseline.rank(ascending=False,method='min')
cmp=el.merge(base[['Drug_ChEMBL_ID','Rank_base']],on='Drug_ChEMBL_ID',how='inner')
out['orig49_rank_shift_max']=int((cmp.Rank_aug-cmp.Rank_base).abs().max())
el[['Rank_aug','Drug_Display_Label','Drug_ChEMBL_ID','T_Drug','A_Drug','V_Drug','V_PRISM','V_aug','V_source','D_Baseline','D_aug']].to_csv(O+'Improved_Drug_Composite_Ranking.csv',index=False)
out['new_drugs']=el[el.V_source=='PRISM'][['Rank_aug','Drug_Display_Label','T_Drug','A_Drug','V_PRISM','D_aug']].round(3).values.tolist()
out['top15']=el.head(15)[['Rank_aug','Drug_Display_Label','T_Drug','A_Drug','V_aug','V_source','D_aug']].round(3).values.tolist()
# ---------- 2a. Does target-level molecular evidence T predict breast-line drug activity? ----------
x=d[d.V_PRISM.notna()]
obs=stats.spearmanr(x.T_Drug,-x.med).statistic
null=np.array([stats.spearmanr(rng.permutation(x.T_Drug.values),-x.med.values).statistic for _ in range(NP)])
out['T_vs_PRISM']=(len(x),round(obs,4),round((np.sum(np.abs(null)>=abs(obs))+1)/(NP+1),4))
# ---------- 2b. Integrated gene score vs DepMap: permutation ----------
g=pd.read_csv(R+'BRCA_157_candidate_integrated_scores_FINAL_VALIDATED.csv')
dep=pd.read_csv(R+'BRCA_Step5_DepMap_Target_Dependency_Evidence.csv')[['Gene_Symbol','Median_Chronos_Score']]
gd=g.merge(dep,on='Gene_Symbol')
gd['Dep']=-gd.Median_Chronos_Score
s=gd.dropna(subset=['Missingness_Aware_Score'])
obs2=stats.spearmanr(s.Missingness_Aware_Score,s.Dep).statistic
null2=np.array([stats.spearmanr(rng.permutation(s.Missingness_Aware_Score.values),s.Dep.values).statistic for _ in range(NP)])
p2=(np.sum(np.abs(null2)>=abs(obs2))+1)/(NP+1)
out['MA_score_vs_DepMap']=(len(s),round(obs2,4),round(p2,4))
st=gd.dropna(subset=['Strict_Four_Omics_Score'])
obs3=stats.spearmanr(st.Strict_Four_Omics_Score,st.Dep).statistic
null3=np.array([stats.spearmanr(rng.permutation(st.Strict_Four_Omics_Score.values),st.Dep.values).statistic for _ in range(NP)])
out['Strict_vs_DepMap']=(len(st),round(obs3,4),round((np.sum(np.abs(null3)>=abs(obs3))+1)/(NP+1),4))
# top-20 strict genes: mean dependency vs random 20 of the strict set
top20=st.nsmallest(20,'Strict_Rank').Dep.mean()
nullt=np.array([rng.choice(st.Dep.values,20,replace=False).mean() for _ in range(NP)])
out['top20_meanDep']=(round(top20,4),round(nullt.mean(),4),round((np.sum(nullt>=top20)+1)/(NP+1),4))
# ---------- 3. Direction-aware analysis ----------
gd['Class']=np.select([(gd.CNV_logFC>0)&(gd.Expression_logFC>0),(gd.CNV_logFC<0)&(gd.Expression_logFC<0)],
                      ['Gain + overexpressed','Loss + underexpressed'],default='Discordant or incomplete')
cls=gd.groupby('Class').agg(N=('Gene_Symbol','size'),Median_Chronos=('Median_Chronos_Score','median'),Mean_Chronos=('Median_Chronos_Score','mean')).round(3)
out['classes']=cls.reset_index().values.tolist()
a=gd[gd.Class=='Gain + overexpressed'].Dep; b=gd[gd.Class!='Gain + overexpressed'].Dep
mw=stats.mannwhitneyu(a,b,alternative='greater'); out['gain_vs_rest_MW']=(len(a),len(b),round(mw.pvalue,4))
# signed concordance score: expression up + CNV up + hypomethylation (meth logFC<0) each scored by percentile in up direction
def pct(v): return v.rank(pct=True)
gd['Signed']=pd.concat([pct(gd.Expression_logFC),pct(gd.CNV_logFC),pct(-gd.Methylation_logFC)],axis=1).mean(axis=1,skipna=False)
ss=gd.dropna(subset=['Signed'])
obs4=stats.spearmanr(ss.Signed,ss.Dep).statistic
null4=np.array([stats.spearmanr(rng.permutation(ss.Signed.values),ss.Dep.values).statistic for _ in range(NP)])
out['Signed_vs_DepMap']=(len(ss),round(obs4,4),round((np.sum(np.abs(null4)>=abs(obs4))+1)/(NP+1),4))
out['signed_top10']=ss.nlargest(10,'Signed')[['Gene_Symbol','Signed','Median_Chronos_Score']].round(3).values.tolist()
gd.to_csv(O+'Direction_Aware_DepMap_Analysis.csv',index=False)
# ---------- figures ----------
plt.rcParams.update({'font.size':9,'font.family':'serif'})
fig,ax=plt.subplots(1,2,figsize=(7.2,2.8))
ax[0].hist(null2,bins=40,color='#9bb7d4'); ax[0].axvline(obs2,color='#b2182b',lw=1.5)
ax[0].set_title('(a) Integrated score vs DepMap',fontsize=9); ax[0].set_xlabel('Spearman ρ under permutation'); ax[0].set_ylabel('Count')
ax[0].text(obs2,ax[0].get_ylim()[1]*0.9,f' observed ρ={obs2:.3f}\n p={p2:.3f}',color='#b2182b',fontsize=8)
ax[1].hist(null4,bins=40,color='#9bb7d4'); ax[1].axvline(obs4,color='#b2182b',lw=1.5)
ax[1].set_title('(b) Direction-aware score vs DepMap',fontsize=9); ax[1].set_xlabel('Spearman ρ under permutation')
ax[1].text(obs4,ax[1].get_ylim()[1]*0.9,f' observed ρ={obs4:.3f}\n p={out["Signed_vs_DepMap"][2]:.3f}',color='#b2182b',fontsize=8)
plt.tight_layout(); plt.savefig(O+'Fig_Permutation.png',dpi=300)
fig,ax=plt.subplots(figsize=(3.5,3.6))
order=['Gain + overexpressed','Loss + underexpressed','Discordant or incomplete']
data=[gd[gd.Class==c].Median_Chronos_Score.dropna() for c in order]
ax.boxplot(data,showfliers=False,widths=0.5); 
for i,v in enumerate(data): ax.scatter(np.random.default_rng(i).normal(i+1,0.06,len(v)),v,s=8,alpha=0.6,color='#2166ac')
ax.axhline(-0.5,ls='--',lw=0.8,color='grey'); ax.set_ylim(-0.75,0.35); ax.annotate('MYC (−1.96) off scale',xy=(3,-0.75),xytext=(2.05,-0.70),fontsize=7,arrowprops=dict(arrowstyle='->',lw=0.6)); ax.set_xticklabels(['Gain +\nover-expr.','Loss +\nunder-expr.','Discordant/\nincomplete'])
ax.set_ylabel('DepMap median Chronos (breast)'); ax.set_title('Dependency by alteration direction',fontsize=9)
plt.tight_layout(); plt.savefig(O+'Fig_Direction.png',dpi=300)
top=el.head(20).iloc[::-1]
fig,ax=plt.subplots(figsize=(3.5,4.2))
cols=['#d6604d' if s=='PRISM' else '#4393c3' for s in top.V_source]
lab=[l if any(ch.isdigit() for ch in l) else l.title() for l in top.Drug_Display_Label]
ax.barh(lab,top.D_aug,color=cols)
ax.set_xlim(0,1.12); ax.set_xlabel('Composite D (augmented)'); ax.set_title('Top 20 drugs after PRISM V expansion',fontsize=9)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color='#4393c3',label='Reviewed V'),Patch(color='#d6604d',label='PRISM-derived V')],fontsize=7,loc='lower right')
plt.tight_layout(); plt.savefig(O+'Fig_Augmented_Composite.png',dpi=300)
import json; json.dump(out,open(O+'results.json','w'),indent=1,default=str); print(json.dumps(out,indent=1,default=str))
