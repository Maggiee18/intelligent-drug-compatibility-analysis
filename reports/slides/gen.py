import json, os
B={'heat':'/_blob/40f164fae633d4ff7c16e0be4d6dc15d','go':'/_blob/a0861ba2ea8794cc76eeab3202bb960b','re':'/_blob/bf49b85346502e13a8773a9837aa75a9','net':'/_blob/e7d63caa6311f1322dd8dd53eefb2a9e','aug':'/_blob/7373e6b0445b6629b98cb26c3328d2ef','dir':'/_blob/701ec1ebe9916fb0a66f22decdf7a299','perm':'/_blob/772c94054b16b3ce1d7b659935d9c7dd','prism':'/_blob/b7eec651e3c5b0ea626f6d7fefc2f3ea'}
def foot(src=''):
    return f'<div class="foot"><p style="font-size:24px">{src or "Intelligent Drug Compatibility Analysis · SRM University AP"}</p><div class="pg"></div></div>'
S={}
S['cover']=f'''<section id="cover" class="dark" style="justify-content:center;gap:48px">
<p class="eyebrow r" style="--i:0">UROP Research · SRM University AP · November 2026</p>
<h1 class="r" style="--i:1;width:1500px">Intelligent Drug Compatibility Analysis</h1>
<p class="lead r" style="--i:2;width:1400px;font-size:40px">Four omics gene prioritisation and evidence graded drug ranking for breast cancer</p>
<div style="width:160px;height:6px;background:#F7A8C4;border-radius:3px"></div>
<p class="r" style="--i:3;font-size:30px;color:#FBF1F4">Sai Meghana Annepu · Devi Harshitha Penugonda · Lakshmi Maheswari Yedumbakula</p>
<p class="body r" style="--i:4">Department of Computer Science and Engineering</p>
<aside>Introduce the team and the one line idea: we use breast cancer patient data to shortlist genes and existing drugs, and we are honest about how much evidence supports each one.</aside>
</section>'''
S['problem']=f'''<section id="problem">
<p class="eyebrow">Motivation</p>
<h2 style="width:1500px">Choosing which drugs to test is the bottleneck</h2>
<p class="lead" style="width:1500px">Repurposing approved drugs is faster and cheaper than building new ones. The hard part is deciding which of thousands of drugs deserve a lab test.</p>
<div class="row">
<div class="card r" style="--i:0"><div class="num">01</div><h3>One view is not enough</h3><p class="body">Most studies use gene activity alone. A change seen in one data type can be noise.</p></div>
<div class="card r" style="--i:1"><div class="num">02</div><h3>Missing data gets hidden</h3><p class="body">Many scores treat “no data” as zero, so an untested drug looks like a bad drug.</p></div>
<div class="card r" style="--i:2"><div class="num">03</div><h3>Rankings go unchecked</h3><p class="body">Results are rarely tested against independent lab experiments on real cancer cells.</p></div>
</div>
{foot()}
<aside>Three gaps motivated the work. Keep this short: one view, hidden gaps, no validation.</aside>
</section>'''
S['aims']=f'''<section id="aims" class="alt">
<p class="eyebrow">Objectives</p>
<h2>What we set out to do</h2>
<div class="col" style="gap:28px">
<div class="row r" style="--i:0;align-items:center"><p class="stat" style="font-family:'Space Grotesk',Arial,sans-serif;font-size:56px;font-weight:700;color:#C2185B;width:110px">1</p><p style="font-size:34px">Rank breast cancer genes using four molecular layers from the <b>same patients</b></p></div>
<div class="row r" style="--i:1;align-items:center"><p style="font-family:'Space Grotesk',Arial,sans-serif;font-size:56px;font-weight:700;color:#C2185B;width:110px">2</p><p style="font-size:34px">Link those genes to existing drugs with <b>graded evidence</b></p></div>
<div class="row r" style="--i:2;align-items:center"><p style="font-family:'Space Grotesk',Arial,sans-serif;font-size:56px;font-weight:700;color:#C2185B;width:110px">3</p><p style="font-size:34px">Never count <b>missing evidence as zero</b>, for genes or for drugs</p></div>
<div class="row r" style="--i:3;align-items:center"><p style="font-family:'Space Grotesk',Arial,sans-serif;font-size:56px;font-weight:700;color:#C2185B;width:110px">4</p><p style="font-size:34px">Test the ranking against <b>independent lab data</b> from DepMap and PRISM</p></div>
</div>
{foot()}
<aside>These four aims map to the six pipeline stages that follow.</aside>
</section>'''
S['data']=f'''<section id="data">
<p class="eyebrow">Materials</p>
<h2>Four views of the same patients, plus drug and lab resources</h2>
<div class="row" style="gap:48px">
<div class="col" style="flex:1.15">
<h3>TCGA BRCA, Firehose 2016</h3>
<table><tr><th style="width:30%">Layer</th><th style="width:48%">What it measures</th><th style="width:22%;text-align:right">Pairs</th></tr>
<tr><td>Expression</td><td>How active a gene is</td><td style="text-align:right">112</td></tr>
<tr><td>Methylation</td><td>Chemical tags that silence genes</td><td style="text-align:right">90</td></tr>
<tr><td>Copy number</td><td>Extra or missing gene copies</td><td style="text-align:right">58</td></tr>
<tr><td>Mutation</td><td>Errors in the DNA code</td><td style="text-align:right">58</td></tr></table>
<p class="note">Each tumour is compared with normal tissue from the same patient.</p>
</div>
<div class="col" style="flex:1">
<h3>Drug and lab resources</h3>
<table><tr><th style="width:42%">Resource</th><th style="width:58%">Used for</th></tr>
<tr><td>Open Targets</td><td>Gene to drug links</td></tr>
<tr><td>ChEMBL 37</td><td>Mechanism, activity, phase</td></tr>
<tr><td>DepMap 26Q3</td><td>Genes cells need</td></tr>
<tr><td>PRISM 24Q2</td><td>Drugs that kill cells</td></tr>
<tr><td>GDSC2</td><td>Dose response coverage</td></tr></table>
</div>
</div>
{foot("Tools: R (limma, clusterProfiler, ReactomePA, httr, ggplot2) and Python (pandas, SciPy)")}
<aside>Emphasise the paired design: it removes person to person differences.</aside>
</section>'''
box=lambda n,t,s,i: f'<div class="card r" style="--i:{i};padding:28px;gap:10px;flex:1"><p class="tag">STAGE {n}</p><h3 style="font-size:30px">{t}</h3><p class="body" style="font-size:24px">{s}</p></div>'
arr='<x-connector head="end" style="width:40px;height:0px;align-self:center;color:#2E6E6B;border-width:3px;flex:none"></x-connector>'
S['pipeline']=f'''<section id="pipeline" class="alt">
<p class="eyebrow">Method overview</p>
<h2>Six stages from patient data to a drug shortlist</h2>
<div class="row" style="gap:12px;align-items:stretch">
{box(1,"Four omics analysis","Paired tests rank 157 genes",0)}{arr}
{box(2,"Pathway enrichment","GO, Reactome, KEGG",1)}{arr}
{box(3,"Drug target evidence","Open Targets and ChEMBL",2)}{arr}
{box(4,"Drug scoring","D = 0.5T + 0.25A + 0.25V",3)}{arr}
{box(5,"Lab validation","DepMap, PRISM, GDSC2",4)}{arr}
{box(6,"Robustness","Baselines, weights, permutations",5)}
</div>
<div class="band"><p><b>Inputs:</b> TCGA BRCA feeds stage 1 · Open Targets and ChEMBL feed stage 3 · DepMap, PRISM and GDSC2 feed stages 5 and 6</p></div>
{foot()}
<aside>Walk left to right. Stage 0, not shown, was a full audit of every input file.</aside>
</section>'''
st=lambda n,l,i: f'<div class="stat r" style="--i:{i};flex:1"><p class="big" style="font-size:68px">{n}</p><p class="lbl">{l}</p></div>'
S['funnel']=f'''<section id="funnel">
<p class="eyebrow">The funnel</p>
<h2>From 30,788 genes to 60 fully scored drugs</h2>
<div class="row" style="gap:24px;align-items:flex-start;margin-top:40px">
{st("30,788","genes measured in at least one layer",0)}{st("1,115","genes measured in all four layers",1)}{st("157","candidate genes after significance filters",2)}{st("91","genes with complete four layer evidence",3)}{st("324","drugs linked to the candidates",4)}{st("60","drugs with complete T, A and V evidence",5)}
</div>
<div style="height:6px;background:linear-gradient(90deg,#F7A8C4,#C2185B);border-radius:3px;margin-top:24px"></div>
<p class="lead" style="width:1500px">Every step narrows the list and records why a gene or drug dropped out.</p>
{foot()}
<aside>60 includes the 11 drugs added by the PRISM extension; the original analysis had 49.</aside>
</section>'''
S['step1']=f'''<section id="step1" class="alt">
<p class="eyebrow">Stage 1</p>
<h2>Each tumour compared with its own normal tissue, four ways</h2>
<div class="row" style="gap:24px">
<div class="card r" style="--i:0"><h3>Expression</h3><p class="body">limma, paired design<br>q &lt; 0.05, |logFC| ≥ 1</p><p class="tag">39 of 96 significant</p></div>
<div class="card r" style="--i:1"><h3>Methylation</h3><p class="body">paired limma, 90 pairs<br>|Δβ| ≥ 0.1</p><p class="tag">all 157 measured</p></div>
<div class="card r" style="--i:2"><h3>Copy number</h3><p class="body">overlap weighted gene values, 58 pairs</p><p class="tag">111 of 151 significant</p></div>
<div class="card r" style="--i:3"><h3>Mutation</h3><p class="body">frequency across 58 patients</p><p class="tag">20 genes mutated</p></div>
</div>
<div class="band"><p><b>Strict score:</b> mean of the four layer percentiles, 91 genes with all layers</p><p><b>Missingness aware score:</b> mean of the layers that exist, all 157 genes. Missing is never zero.</p></div>
{foot()}
<aside>Each layer score is a percentile between 0 and 1, so the layers can be averaged fairly.</aside>
</section>'''
genes=[("1","RYR3","0.796"),("2","NR5A2","0.660"),("3","MMP9","0.644"),("4","HOXA4","0.641"),("5","ANGPT1","0.602"),("6","CLDN11","0.592"),("7","ALPL","0.583"),("8","MEIS2","0.572"),("9","LEPR","0.558"),("10","PTGS2","0.554")]
rows=''.join(f'<tr><td>{a}</td><td>{b}</td><td style="text-align:right">{c}</td></tr>' for a,b,c in genes)
S['genes']=f'''<section id="genes" style="flex-direction:row;gap:64px;padding:128px 128px 160px">
<div class="col" style="flex:1;gap:28px">
<p class="eyebrow">Result · gene ranking</p>
<h2 style="font-size:52px">RYR3, NR5A2 and MMP9 lead the strict ranking</h2>
<table style="font-size:26px"><tr><th style="width:18%">Rank</th><th style="width:47%">Gene</th><th style="width:35%;text-align:right">Score</th></tr>{rows}</table>
<p class="note">Stable under reweighting: Spearman 0.93 to 0.99</p>
</div>
<img class="fig" src="{B['heat']}" alt="Heatmap of four omics evidence across the candidate genes" style="width:410px;height:776px;object-fit:contain">
<aside>MMP9, ANGPT1 and PTGS2 already have drugs that block them, which is why they matter for repurposing. RYR3 ranks first because it changes in all four layers.</aside>
</section>'''
S['enrich']=f'''<section id="enrich" class="alt">
<p class="eyebrow">Stage 2 · enrichment</p>
<h2>The genes share signalling control and protein recycling roles</h2>
<div class="row" style="gap:32px">
<div class="col" style="flex:1;gap:16px"><img class="fig" src="{B['go']}" alt="GO Biological Process dot plot" style="width:816px;height:520px;object-fit:contain"><p class="body"><b>GO Biological Process:</b> 8 terms, mostly negative regulation of signalling</p></div>
<div class="col" style="flex:1;gap:16px"><img class="fig" src="{B['re']}" alt="Reactome dot plot" style="width:816px;height:520px;object-fit:contain"><p class="body"><b>Reactome:</b> 2 pathways, deubiquitination. KEGG: none.</p></div>
</div>
{foot("91 strict genes tested against the 1,115 gene background, BH adjusted p &lt; 0.05")}
<aside>Enrichment shows what the genes do together; it does not decide drug scores.</aside>
</section>'''
S['drugs']=f'''<section id="drugs" style="flex-direction:row;gap:56px">
<img class="fig" src="{B['net']}" alt="Gene drug network" style="width:1000px;height:780px;object-fit:contain">
<div class="col" style="flex:1;gap:36px;justify-content:center">
<p class="eyebrow">Stage 3 · drug evidence</p>
<h2 style="font-size:52px">765 evidence records link the genes to 324 drugs</h2>
<div class="stat"><p class="big" style="font-size:60px">76 / 157</p><p class="lbl">genes with a confirmed human ChEMBL target</p></div>
<div class="stat"><p class="big" style="font-size:60px">351</p><p class="lbl">gene drug pairs from Open Targets and ChEMBL</p></div>
</div>
<aside>Where Open Targets and ChEMBL disagreed, for example on clinical phase, the disagreement was recorded, not hidden.</aside>
</section>'''
S['formula']=f'''<section id="formula" class="dark" style="justify-content:center;gap:56px">
<p class="eyebrow">Stage 4 · evidence graded score</p>
<p class="formula">D = 0.50 T + 0.25 A + 0.25 V</p>
<div class="row">
<div class="card r" style="--i:0"><h3>T · Target</h3><p class="body">How strongly the drug’s gene is altered in tumours</p></div>
<div class="card r" style="--i:1"><h3>A · Action</h3><p class="body">Whether the drug pushes the gene the useful way</p></div>
<div class="card r" style="--i:2"><h3>V · Validation</h3><p class="body">Independent lab evidence the drug works on cancer cells</p></div>
</div>
<p class="lead">A drug is scored only when all three are known. Missing means “not assessed”, never zero.</p>
<aside>Weights were set by our supervisor. Target evidence gets half because it is the only part every drug has.</aside>
</section>'''
S['topdrugs']=f'''<section id="topdrugs" style="flex-direction:row;gap:64px">
<div class="col" style="flex:1;gap:28px">
<p class="eyebrow">Result · drug ranking</p>
<h2 style="font-size:52px">MMP9, COX 2 and FAK inhibitors top the list</h2>
<table style="font-size:26px"><tr><th style="width:14%">Rank</th><th style="width:44%">Drug</th><th style="width:22%">Target</th><th style="width:20%;text-align:right">D</th></tr>
<tr><td>1</td><td>Andecaliximab</td><td>MMP9</td><td style="text-align:right">0.822</td></tr>
<tr><td>2 to 4</td><td>Celecoxib, etoricoxib, valdecoxib</td><td>PTGS2</td><td style="text-align:right">0.777</td></tr>
<tr><td>5</td><td>CTS-1027 (new)</td><td>MMP9</td><td style="text-align:right">0.734</td></tr>
<tr><td>6</td><td>Parecoxib (new)</td><td>PTGS2</td><td style="text-align:right">0.733</td></tr>
<tr><td>7 to 10</td><td>Defactinib, VS-4718 and others</td><td>PTK2</td><td style="text-align:right">0.717</td></tr></table>
<p class="note">“New” drugs gained V through the PRISM extension: 49 → 60 fully scored.</p>
</div>
<img class="fig" src="{B['aug']}" alt="Top 20 drugs by composite score" style="width:660px;height:790px;object-fit:contain">
<aside>Red bars in the chart are drugs whose validation evidence came from PRISM.</aside>
</section>'''
S['validation']=f'''<section id="validation" class="alt">
<p class="eyebrow">Stages 5 and 6 · held out check</p>
<h2>The original score did not predict which genes cancer cells need</h2>
<div class="row" style="gap:64px;align-items:center">
<div class="stat" style="flex:1"><p class="big" style="font-size:120px">ρ = −0.085</p><p class="lbl" style="font-size:30px">integrated score vs DepMap dependency, 156 genes, p = 0.289</p></div>
<div style="flex:1"><table style="font-size:26px"><tr><th style="width:60%">Method</th><th style="width:40%;text-align:right">Spearman ρ</th></tr>
<tr><td>Expression only</td><td style="text-align:right">−0.056</td></tr><tr><td>Methylation only</td><td style="text-align:right">−0.143</td></tr><tr><td>Copy number only</td><td style="text-align:right">0.037</td></tr><tr><td>Mutation only</td><td style="text-align:right">−0.005</td></tr><tr><td>Integrated</td><td style="text-align:right">−0.085</td></tr></table></div>
</div>
<p class="lead">Stable is not the same as predictive: the ranking barely moved under reweighting, yet none of these scores tracked dependency.</p>
{foot("DepMap Public 26Q3, 67 breast models with CRISPR data")}
<aside>Present this honestly. It is the reason for the improvement on the next slide.</aside>
</section>'''
S['finding']=f'''<section id="finding" style="flex-direction:row;gap:64px">
<div class="col" style="flex:1;gap:36px;justify-content:center">
<p class="eyebrow">Key finding</p>
<h2 style="font-size:56px">Direction matters: gained and overactive genes are the ones cancer cells need</h2>
<div class="stat"><p class="big">p = 0.0019</p><p class="lbl">17 genes with copy gain and overexpression vs the other 139</p></div>
<div class="stat"><p class="big">ρ = 0.22</p><p class="lbl">signed score vs dependency, 91 genes, permutation p = 0.037</p></div>
</div>
<img class="fig" src="{B['dir']}" alt="DepMap dependency by alteration direction" style="width:760px;height:780px;object-fit:contain">
<aside>The old score measured how much a gene changed. Using the direction of change turns the null result into a positive one. It holds without MYC.</aside>
</section>'''
S['perm']=f'''<section id="perm" class="alt">
<p class="eyebrow">Permutation tests · 10,000 shuffles</p>
<h2>Only the direction aware score beats chance</h2>
<img class="fig" src="{B['perm']}" alt="Permutation null distributions for the two scores" style="width:1664px;height:560px;object-fit:contain">
<p class="lead">(a) Original score sits inside the null, p = 0.196. (b) Signed score sits in the upper tail, p = 0.037.</p>
{foot()}
<aside>Shuffling the scores shows what chance alone looks like.</aside>
</section>'''
S['prism']=f'''<section id="prism" style="flex-direction:row;gap:56px">
<div class="col" style="flex:1;gap:32px;justify-content:center">
<p class="eyebrow">Extension · PRISM</p>
<h2 style="font-size:52px">PRISM adds coverage but measures general toxicity</h2>
<div class="stat"><p class="big" style="font-size:60px">10 → 118</p><p class="lbl">drugs matched to the PRISM screen</p></div>
<div class="stat"><p class="big" style="font-size:60px">ρ = −0.46</p><p class="lbl">agreement with reviewed evidence on 15 shared drugs</p></div>
<p class="body">One dose of 2.5 μM. Use alongside reviewed evidence, not instead of it.</p>
</div>
<img class="fig" src="{B['prism']}" alt="PRISM response heatmap in breast cancer cell lines" style="width:960px;height:780px;object-fit:contain">
<aside>Many COX inhibitors did not kill breast cells at this dose, which explains the disagreement.</aside>
</section>'''
u=[("Paired design","Every tumour compared with the same patient’s normal tissue"),("Missingness aware","Missing data is never counted as zero"),("Evidence graded drugs","Target, action and lab evidence, scored only when complete"),("Independent validation","Tested against DepMap and PRISM, unused in building it"),("Direction aware","Gain plus overexpression predicts dependency"),("Full audit trail","Numerical checks, recorded disagreements, permutation tests")]
cards=''.join(f'<div class="card r" style="--i:{i}"><div class="num" style="font-size:44px">{i+1:02d}</div><h3>{a}</h3><p class="body">{b}</p></div>' for i,(a,b) in enumerate(u))
S['unique']=f'''<section id="unique" class="alt">
<p class="eyebrow">Contributions</p>
<h2>What makes this framework different</h2>
<div style="display:grid;grid-template-columns:1fr 1fr 1fr;gap:24px">{cards}</div>
{foot()}
<aside>These six points are the contributions for the paper.</aside>
</section>'''
S['limits']=f'''<section id="limits">
<p class="eyebrow">Limitations and next steps</p>
<h2>What to strengthen next</h2>
<div class="row" style="gap:48px">
<div class="col" style="flex:1"><h3>Limitations</h3><ul style="font-size:28px;line-height:1.5;color:#5E4A57;margin:0;padding-left:36px"><li>58 to 112 paired patients per layer</li><li>Sparse mutations: 137 of 157 genes unmutated</li><li>81 genes without a ChEMBL target</li><li>PRISM tests one dose; cell lines, not patients</li></ul></div>
<div class="col" style="flex:1"><h3>Next steps</h3><ul style="font-size:28px;line-height:1.5;color:#5E4A57;margin:0;padding-left:36px"><li>Make the signed score the main gene score</li><li>Test in a second cohort: METABRIC or CPTAC</li><li>Add dose response data for target specific V</li><li>Extend to drug drug interaction evidence</li></ul></div>
</div>
<p class="lead">The drug scores rank candidates for lab testing. They are not treatment recommendations.</p>
{foot()}
<aside>Close the honesty loop before the conclusion.</aside>
</section>'''
S['conclusion']=f'''<section id="conclusion" class="dark" style="justify-content:center;gap:48px">
<p class="eyebrow">Conclusion</p>
<h2 style="font-size:64px;width:1600px">Molecular evidence predicts what cancer cells need only when the direction of change is used</h2>
<div class="row">
<div class="stat r" style="--i:0;flex:1"><p class="big">91</p><p class="lbl">genes ranked on four layers, led by RYR3, NR5A2, MMP9</p></div>
<div class="stat r" style="--i:1;flex:1"><p class="big">60</p><p class="lbl">drugs with complete evidence, led by andecaliximab</p></div>
<div class="stat r" style="--i:2;flex:1"><p class="big">p = 0.002</p><p class="lbl">gain plus overexpression marks dependent genes</p></div>
</div>
<p style="font-size:44px;font-family:'Space Grotesk',Arial,sans-serif;font-weight:700;color:#FBF1F4">Thank you · Questions?</p>
<p class="body">Sai Meghana Annepu · Devi Harshitha Penugonda · Lakshmi Maheswari Yedumbakula</p>
<aside>End on the single finding and invite questions.</aside>
</section>'''
order=['cover','problem','aims','data','pipeline','funnel','step1','genes','enrich','drugs','formula','topdrugs','validation','finding','perm','prism','unique','limits','conclusion']
for k in order: open(f'project/slides/{k}.html','w').write(S[k])
idx={"v":5,"createdOnFiles":{"v":1,"at":"2026-11-24T14:40:00Z"},"lists":"css","format":{"v":1,"shared":["project/deck.css"]},"title":"Intelligent Drug Compatibility Analysis","order":order,
"sections":{"s1":{"description":"Why the problem matters and what we aimed to do","start":"cover"},"s2":{"description":"Data and the six stage method","start":"data"},"s3":{"description":"Results for genes, pathways and drugs","start":"genes"},"s4":{"description":"Validation and the direction aware finding","start":"validation"},"s5":{"description":"Contributions, limits and conclusion","start":"unique"}},
"cover":"cover","faces":{"space-grotesk":{"family":"Space Grotesk","href":"https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@300..700&family=Inter:wght@400;600&display=swap"},"inter":{"family":"Inter","href":"https://fonts.googleapis.com/css2?family=Inter:wght@400;600&display=swap"}},"designSystems":[]}
json.dump(idx,open('project/deck.json','w'),ensure_ascii=False)
print('ok')

# ---------- 12 content slide version ----------
S['cover']=S['cover'].replace('<p class="eyebrow r"','<x-shape kind="ellipse" style="position:absolute;left:1260px;top:-180px;width:900px;height:900px;background:#C2185B;opacity:0.22"></x-shape><x-shape kind="ellipse" style="position:absolute;left:1500px;top:560px;width:560px;height:560px;background:#F7A8C4;opacity:0.16"></x-shape><p class="eyebrow r"',1)
S['problem']=f'''<section id="problem">
<p class="eyebrow">Motivation and aim</p>
<h2 style="width:1600px">Choosing which existing drugs to test for breast cancer is the bottleneck</h2>
<div class="row">
<div class="card r" style="--i:0"><div class="num">01</div><h3>One view is not enough</h3><p class="body">Most studies use gene activity alone. A change seen in one data type can be noise.</p></div>
<div class="card r" style="--i:1"><div class="num">02</div><h3>Missing data gets hidden</h3><p class="body">Many scores treat “no data” as zero, so an untested drug looks like a bad drug.</p></div>
<div class="card r" style="--i:2"><div class="num">03</div><h3>Rankings go unchecked</h3><p class="body">Results are rarely tested against lab experiments on real cancer cells.</p></div>
</div>
<div class="band"><p><b>Our aim:</b> rank genes on four molecular layers from the same patients, link them to drugs with graded evidence, never count missing evidence as zero, and test everything against independent lab data.</p></div>
{foot()}
<aside>Three gaps, one aim. Repurposing approved drugs is faster and cheaper than building new ones; the hard part is choosing.</aside>
</section>'''
st2=lambda n,l: f'<div class="stat" style="flex:1"><p class="big" style="font-size:52px">{n}</p><p class="lbl" style="font-size:24px">{l}</p></div>'
S['pipeline']=f'''<section id="pipeline" class="alt">
<p class="eyebrow">Method overview</p>
<h2>Six stages from patient data to a drug shortlist</h2>
<div class="row" style="gap:12px;align-items:stretch">
{box(1,"Four omics analysis","Paired tests rank 157 genes",0)}{arr}
{box(2,"Pathway enrichment","GO, Reactome, KEGG",1)}{arr}
{box(3,"Drug target evidence","Open Targets and ChEMBL",2)}{arr}
{box(4,"Drug scoring","D = 0.5T + 0.25A + 0.25V",3)}{arr}
{box(5,"Lab validation","DepMap, PRISM, GDSC2",4)}{arr}
{box(6,"Robustness","Baselines, weights, permutations",5)}
</div>
<div style="height:4px;background:linear-gradient(90deg,#F7A8C4,#C2185B);border-radius:2px"></div>
<div class="row" style="gap:20px">
{st2("30,788","genes measured")}{st2("1,115","in all four layers")}{st2("157","candidate genes")}{st2("91","complete evidence")}{st2("324","linked drugs")}{st2("60","fully scored drugs")}
</div>
{foot()}
<aside>Top row is the method; bottom row is the funnel each stage narrows. Stage 0, not shown, audited every input file. 60 includes 11 drugs added by the PRISM extension.</aside>
</section>'''
S['drugrank']=f'''<section id="drugrank" style="flex-direction:row;gap:56px">
<div class="col" style="flex:1;gap:28px">
<p class="eyebrow">Stage 4 · drug ranking</p>
<h2 style="font-size:50px">MMP9, COX 2 and FAK inhibitors top the evidence graded list</h2>
<div class="band" style="padding:24px 32px"><p style="font-family:'Space Grotesk',Arial,sans-serif;font-size:44px;font-weight:700">D = 0.50 T + 0.25 A + 0.25 V</p><p style="font-size:24px;color:#E3C9D6">Target · Action · Validation. Scored only when all three are known.</p></div>
<table style="font-size:26px"><tr><th style="width:16%">Rank</th><th style="width:44%">Drug</th><th style="width:20%">Target</th><th style="width:20%;text-align:right">D</th></tr>
<tr><td>1</td><td>Andecaliximab</td><td>MMP9</td><td style="text-align:right">0.822</td></tr>
<tr><td>2 to 4</td><td>Celecoxib and two others</td><td>PTGS2</td><td style="text-align:right">0.777</td></tr>
<tr><td>5</td><td>CTS-1027 (new)</td><td>MMP9</td><td style="text-align:right">0.734</td></tr>
<tr><td>7 to 10</td><td>Defactinib and others</td><td>PTK2</td><td style="text-align:right">0.717</td></tr></table>
</div>
<img class="fig" src="{B['aug']}" alt="Top 20 drugs by composite score" style="width:640px;height:790px;object-fit:contain">
<aside>T is how strongly the drug's gene is altered, A whether the drug pushes it the useful way, V independent lab evidence. PRISM matching raised fully scored drugs from 49 to 60, but PRISM tests one dose and disagrees with reviewed evidence (rho -0.46), so treat it as supporting evidence only.</aside>
</section>'''
S['finding']=S['finding'].replace('<div class="stat"><p class="big">ρ = 0.22</p><p class="lbl">signed score vs dependency, 91 genes, permutation p = 0.037</p></div>','<div class="stat"><p class="big">ρ = 0.22</p><p class="lbl">signed score vs dependency, 91 genes, permutation p = 0.037 (original score p = 0.196)</p></div>')
S['conclusion']=f'''<section id="conclusion" class="dark">
<p class="eyebrow">Conclusion and next steps</p>
<h2 style="font-size:56px;width:1600px">Molecular evidence predicts what cancer cells need only when the direction of change is used</h2>
<div class="row">
<div class="stat r" style="--i:0;flex:1"><p class="big">91</p><p class="lbl">genes ranked on four layers, led by RYR3, NR5A2, MMP9</p></div>
<div class="stat r" style="--i:1;flex:1"><p class="big">60</p><p class="lbl">drugs with complete evidence, led by andecaliximab</p></div>
<div class="stat r" style="--i:2;flex:1"><p class="big">p = 0.002</p><p class="lbl">gain plus overexpression marks dependent genes</p></div>
</div>
<div class="row" style="gap:48px">
<div class="col" style="flex:1;gap:12px"><h3 style="color:#FBF1F4">Limitations</h3><p class="body">58 to 112 paired patients; sparse mutations; 81 genes without a drug target; PRISM tests one dose in cell lines.</p></div>
<div class="col" style="flex:1;gap:12px"><h3 style="color:#FBF1F4">Next steps</h3><p class="body">Adopt the signed score, test in METABRIC or CPTAC, add dose response data, extend to drug drug interactions.</p></div>
</div>
{foot()}
<aside>The drug scores rank candidates for lab testing. They are not treatment recommendations.</aside>
</section>'''
S['thanks']=f'''<section id="thanks" class="dark" style="justify-content:center;align-items:center;gap:40px">
<x-shape kind="ellipse" style="position:absolute;left:-200px;top:520px;width:760px;height:760px;background:#C2185B;opacity:0.2"></x-shape>
<x-shape kind="ellipse" style="position:absolute;left:1440px;top:-220px;width:700px;height:700px;background:#F7A8C4;opacity:0.14"></x-shape>
<h1 style="text-align:center">Thank you</h1>
<p class="lead" style="text-align:center;font-size:40px">Questions and discussion</p>
<div style="width:160px;height:6px;background:#F7A8C4;border-radius:3px"></div>
<p style="font-size:30px;color:#FBF1F4;text-align:center">Sai Meghana Annepu · Devi Harshitha Penugonda · Lakshmi Maheswari Yedumbakula</p>
<p class="body" style="text-align:center">Department of Computer Science and Engineering, SRM University AP</p>
<aside>Invite questions.</aside>
</section>'''
order=['cover','problem','data','pipeline','step1','genes','enrich','drugs','drugrank','validation','finding','unique','conclusion','thanks']
for k in order: open(f'project/slides/{k}.html','w').write(S[k])
idx['order']=order; idx['sections']={"s1":{"description":"Why the problem matters","start":"cover"},"s2":{"description":"Data and the six stage method","start":"data"},"s3":{"description":"Results for genes, pathways and drugs","start":"genes"},"s4":{"description":"Validation and the direction aware finding","start":"validation"},"s5":{"description":"Contributions and conclusion","start":"unique"}}
json.dump(idx,open('project/deck.json','w'),ensure_ascii=False)
print('v2 ok')
