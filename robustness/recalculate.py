"""Reconstruct ranking stability from four archived settings and paired default runs."""
import sys,json,re,argparse
from pathlib import Path
import numpy as np
import pandas as pd
TRIAL=Path(__file__).resolve().parent
ROOT=TRIAL.parent
sys.path.insert(0,str(ROOT/'scoring'))
from core import drug_repositioning_pipeline as core
OUT=ROOT/'outputs/robustness'
DATA=ROOT/'data'
ALGS=['A1_reverse_correlation','A2_KS_GSEA_reversal','A3_weighted_RGES_like','A4_network_propagation']
def key(x):return re.sub('_+','_',str(x)).casefold()
def read(p,**kw):return pd.read_csv(p,sep='\t',**kw)
def save(x,name):
    OUT.mkdir(exist_ok=True,parents=True)
    x.to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    expected=DATA/(name+'.tsv')
    if expected.exists():
        keys=[c for c in ('setting','key','algorithm','k') if c in x]
        normalize=lambda t:t.sort_values(keys).reset_index(drop=True)
        pd.testing.assert_frame_equal(normalize(x),normalize(read(expected)),check_dtype=False,rtol=1e-10,atol=1e-12)

def top_info(group,k):
    g=group[np.isfinite(group.score)].sort_values(['score','drug_id'],ascending=[False,True],kind='mergesort').drop_duplicates('drug_id')
    if len(g)<k:return g.drug_id.tolist(),False,0
    cutoff=g.score.iloc[k-1];tied=g.score.eq(cutoff)
    return g.drug_id.head(k).tolist(),bool(tied.sum()>1),int(tied.sum())

def parameters():
    settings=json.loads((TRIAL/'parameter_settings.json').read_text(encoding='utf-8'))
    inputs=core.load_disease_signatures(TRIAL/'representative_disease_signatures.tsv')
    ranked={};cutoffs=[];sizes=[]
    for setting in settings:
        name=setting['setting'];p=TRIAL/(name+'.tsv.gz')
        d=read(p,usecols=['algorithm','contrast_id','drug_id','score']);d['key']=d.contrast_id.map(key)
        for (unit,a),g in d.groupby(['key','algorithm']):
            for k in [20,50]:
                ids,ties,n=top_info(g,k);ranked[(name,unit,a,k)]=set(ids)
                cutoffs.append(dict(setting=name,key=unit,algorithm=a,k=k,n_scored=len(g),cutoff_has_ties=ties,n_at_cutoff_score=n))
        cfg=core.PipelineConfig(disease_signatures=TRIAL/'representative_disease_signatures.tsv',drug_signatures=ROOT/'work/pipeline/prepared_inputs/drug_signatures_lincs_gse70138.tsv.gz',out_dir=OUT,fdr_cutoff=setting['fdr_cutoff'],lfc_cutoff=setting['lfc_cutoff'],top_n_genes=setting['top_n_genes'])
        for _,g in inputs.groupby('signature_id'):
            sel,up,down=core.select_signature_genes(g,cfg);k=key(g.contrast_id.iloc[0]);raw=g[(g.FDR.fillna(1)<=cfg.fdr_cutoff)&(g.logFC.abs()>=cfg.lfc_cutoff)] if g.FDR.notna().any() else g[g.logFC.abs()>=cfg.lfc_cutoff]
            pre_cap=pd.concat([raw[raw.logFC>0].nlargest(cfg.top_n_genes,'logFC'),raw[raw.logFC<0].assign(absfc=lambda x:x.logFC.abs()).nlargest(cfg.top_n_genes,'absfc')]) if len(raw)>cfg.top_n_genes*2 else raw
            sizes.append(dict(setting=name,key=k,n_compact_genes=len(g),n_threshold_genes=len(raw),n_selected_genes=len(sel),n_up=len(up),n_down=len(down),fallback_used=len(pre_cap)<cfg.min_gene_set_size*2,spearman_input_genes=len(g)))
    comparisons=[]
    for (name,unit,a,k),ids in ranked.items():
        if name=='default' or k!=50:continue
        default=ranked[('default',unit,a,k)];comparisons.append(dict(setting=name,key=unit,algorithm=a,k=k,n_overlap=len(ids&default),n_union=len(ids|default),jaccard=len(ids&default)/len(ids|default)))
    comp=pd.DataFrame(comparisons);assert len(comp)==132
    save(comp,'parameter_sensitivity_harmonized');save(pd.DataFrame(cutoffs),'parameter_cutoff_tie_audit');save(pd.DataFrame(sizes),'parameter_actual_input_sizes')
    summary=comp.groupby(['setting','algorithm']).jaccard.agg(['count','mean','min','max']).reset_index();save(summary,'parameter_sensitivity_summary')
    overall=pd.DataFrame([dict(group='all_four',n=len(comp),mean=comp.jaccard.mean()),dict(group='DEG_filter_responsive',n=int(comp.algorithm.ne(ALGS[0]).sum()),mean=comp.loc[comp.algorithm.ne(ALGS[0]),'jaccard'].mean())]);save(overall,'parameter_overall_summary')

def paired():
    def scores(stem):
        d=read(TRIAL/(stem+'.tsv.gz'))
        d['key']=d.contrast_id.map(key)
        assert not d.duplicated(['key','algorithm','drug_id']).any()
        return {(unit,alg):g.set_index('drug_id').score.sort_index()
                for (unit,alg),g in d.groupby(['key','algorithm'])}
    a,b=scores('official'),scores('rerun')
    assert set(a)==set(b) and len(a)==44
    rows=[]
    for pair,x in a.items():
        y=b[pair]
        assert x.index.equals(y.index)
        err=(x-y).abs().max()
        assert np.allclose(x,y,atol=1e-12,rtol=0,equal_nan=False)
        overlaps=[]
        for k in (20,50):
            # Index is already ordered by drug ID, so stable score sorting resolves ties.
            X,Y=(set(z.sort_values(ascending=False,kind='stable').head(k).index) for z in (x,y))
            overlaps.append(len(X&Y)/len(X|Y))
        rows.append((*pair,len(x),err,*overlaps))
    f=pd.DataFrame(rows,columns=['key','algorithm','n','max_error','j20','j50'])
    assert (f[['j20','j50']]==1).all().all()
    save(f,'matched_reruns')
    print('Verified 44 pairs of complete score lists at K = 20 and 50.')
if __name__=='__main__':
    parameters()
    print('Verified 132 perturbation comparisons, selected gene counts and cutoff ties.')
    paired()
