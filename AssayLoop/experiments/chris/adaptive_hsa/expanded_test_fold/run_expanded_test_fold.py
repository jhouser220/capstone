"""Reconstructed from the original expanded-test runner in the chat.
Same frozen model, acquisition, cohort, metrics and statistical settings.
Source formatting and persistence/reporting differ; not a byte-identical recovery.
"""
import argparse, hashlib, importlib.util, itertools, json, logging, os, pickle
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from datasets import load_dataset
from assaybench.data.screen_sets import manifest_path
from assayloop.tasks.screen_sets import load_screens
from assayloop.experiment.runner import RunConfig, run_one_screen
from assayloop.acquisitions.greedy_from_model import GreedyFromModel
from assayloop.amortized.text_embed import (EMBED_MODEL, EmbeddingCache, OpenAITextEmbedder, embed_texts, screen_description_text, _text_key)
logging.basicConfig(level=logging.WARNING)
ARMS=['HSA','Fixed_25','Fixed_75','AdaptiveHSA']
COMPARISONS=[('AdaptiveHSA','HSA'),('AdaptiveHSA','Fixed_25'),('AdaptiveHSA','Fixed_75')]
SEED=0; DRAW=0; POSTERIOR_SEED=2026101701; DEVICE='cpu'; MIN_GENES=18000
BOOTSTRAP_REPS=50000; PERMUTATION_REPS=250000
DATASET_REVISION='fa2ed4195d2eea1e5ed570d1a67c21e47650962d'
p=argparse.ArgumentParser()
for name in ['v1','runner','warm','bundle','checkpoint','out']:
    p.add_argument('--'+name,required=True,type=Path)
p.add_argument('--allow-new-embeddings',action='store_true')
a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
def sha256_file(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''): h.update(block)
    return h.hexdigest()
fingerprint=hashlib.sha256(a.v1.read_bytes()+a.runner.read_bytes()+a.warm.read_bytes()).hexdigest()[:12]
assert fingerprint=='aef47288107b', fingerprint
spec=importlib.util.spec_from_file_location('adaptive_hsa_v1',a.v1)
v1=importlib.util.module_from_spec(spec); spec.loader.exec_module(v1)
original=v1.load_original_runner(a.runner)
assert (v1.INITIAL_HSA_WEIGHT,v1.MIN_HSA_WEIGHT,v1.MAX_HSA_WEIGHT,v1.LEARNING_RATE,v1.SUPPORT_SHRINKAGE)==(.75,.10,.90,2.,10.)
checkpoint_hash=sha256_file(a.checkpoint/'model_last.pt')
assert checkpoint_hash=='c5a58d77c43916cd1261410cc0085fc45877dd7888db09aed9022002738d39f4'
print('Frozen Adaptive HSA and checkpoint verified.',flush=True)
all_screens=load_screens(target_set='test'); assert len(all_screens)==334
screens=sorted([s for s in all_screens if s.num_genes>MIN_GENES],key=lambda s:s.dataset_name)
assert len(screens)==146
ids=[s.dataset_name for s in screens]; assert len(set(ids))==146
screen_by={s.dataset_name:s for s in screens}
raw=load_dataset('Genentech/assaybench','biogrid',split='train',revision=DATASET_REVISION)
metadata=raw.select_columns(['dataset_name','source_id','yearfold0'])
publication_map={str(r['dataset_name']):str(r['source_id']) for r in metadata if r['yearfold0']=='test'}
publication_map={sid:publication_map[sid] for sid in ids}; assert len(set(publication_map.values()))==34
del raw,metadata
previous_publications=set()
for name in ['assayloop-test','assayloop-validation']:
    manifest=yaml.safe_load(Path(manifest_path(name)).read_text())
    previous_publications.update(str(s['source_id']) for s in manifest['screens'])
previous_publications.update({'41860961','38467609','39715471','40098013','42557320','41610849'})
template=a.bundle/'banks'/'1566.npz'
with np.load(template,allow_pickle=False) as b:
    genes=b['genes'].astype(str).tolist(); residual=b['residual'].copy(); availability=b['availability'].copy(); scalar_c=float(b['scalar_c']); donors=tuple(b['donor_publications'].astype(str))
assert len(set(donors))==134 and residual.shape==(len(genes),32)
assert not(set(publication_map.values())&set(donors))
axis=set(genes); zero_mean=np.zeros(32,dtype=np.float64)
def hit_group(n): return '<50' if n<50 else '50-199' if n<200 else '200-499' if n<500 else '500+'
pools={}; screen_hashes={}; preflight_rows=[]; cache=EmbeddingCache(); descriptions={}; cache_keys={}
for sid in ids:
    rec=screen_by[sid]; assert len(set(rec.genes))==rec.num_genes
    pool=sorted(set(rec.genes)&axis); assert len(pool)>=1000; pools[sid]=pool
    screen_hashes[sid]=hashlib.sha256(pickle.dumps(rec,protocol=4)).hexdigest()
    desc=screen_description_text(rec); key=_text_key(desc,model=EMBED_MODEL); descriptions[sid]=desc; cache_keys[sid]=key
    vec=cache.get(key)
    if vec is not None: assert np.asarray(vec).shape==(1536,) and np.isfinite(vec).all() and np.linalg.norm(vec)>0
    publication=publication_map[sid]
    preflight_rows.append(dict(screen=sid,publication=publication,n_genes=rec.num_genes,total_hits=rec.total_hits,pool_size=len(pool),genes_excluded_from_pool=rec.num_genes-len(pool),previous_publication=publication in previous_publications,cached_embedding=vec is not None,hit_group=hit_group(rec.total_hits)))
preflight=pd.DataFrame(preflight_rows); preflight.to_csv(a.out/'expanded_preflight.csv',index=False)
fresh=preflight[~preflight.previous_publication]
assert len(fresh)==65 and fresh.publication.nunique()==19
assert int(preflight.total_hits.sum())==45058 and int(fresh.total_hits.sum())==21620
assert preflight.groupby('hit_group').size().to_dict()=={'<50':47,'50-199':46,'200-499':23,'500+':30}
assert (preflight.total_hits>0).all()
print('Preflight: 146 screens, 34 publications, 65 disjoint screens / 19 publications; zero donor overlap.',flush=True)
missing=[sid for sid in ids if cache.get(cache_keys[sid]) is None]
print('Missing embeddings:',len(missing),flush=True)
if missing:
    if not a.allow_new_embeddings: raise SystemExit(3)
    assert os.environ.get('OPENAI_API_KEY') and EMBED_MODEL=='text-embedding-3-small'
    embed_texts([descriptions[sid] for sid in missing],OpenAITextEmbedder(model=EMBED_MODEL),cache=cache,save=True)
os.environ.pop('OPENAI_API_KEY',None); os.environ.pop('OPENAI_BASE_URL',None)
desc_by={sid:original.cached_description(screen_by[sid]) for sid in ids}
for vec in desc_by.values(): assert vec.shape==(1536,) and np.isfinite(vec).all() and np.linalg.norm(vec)>0
print('All 146 embeddings verified.',flush=True)
preflight['cached_embedding']=True
asset_hashes=dict(checkpoint=checkpoint_hash,historical_template=sha256_file(template),screen_hashes=screen_hashes,embeddings={sid:hashlib.sha256(desc_by[sid].tobytes()).hexdigest() for sid in ids},candidate_pools={sid:hashlib.sha256('\n'.join(pools[sid]).encode()).hexdigest() for sid in ids})
version=hashlib.sha256(Path(__file__).read_bytes()+fingerprint.encode()+json.dumps(asset_hashes,sort_keys=True).encode()).hexdigest()[:12]
out=a.out/version; out.mkdir(parents=True,exist_ok=True); completed=out/'completed_arms'; completed.mkdir(exist_ok=True)
preflight.to_csv(out/'screen_inventory.csv',index=False); np.savez_compressed(out/'description_embeddings.npz',**desc_by)
provenance=dict(version=version,original_run='ed24a924b97c',runner_reconstructed_from_chat=True,development_fingerprint=fingerprint,dataset='Genentech/assaybench',dataset_revision=DATASET_REVISION,screen_set='test',min_genes_exclusive=MIN_GENES,screens=ids,publications=publication_map,previous_publications=sorted(previous_publications),candidate_pool='library_intersect_bank',historical_prior_mean='zero',seed=SEED,posterior_draw=DRAW,posterior_seed=POSTERIOR_SEED,arms=ARMS,rounds=10,batch_size=100,warm_start_size=0,llm_generation_calls=0,new_embedding_screens=len(missing),adaptive_parameters_changed=False,asset_hashes=asset_hashes,analysis_plan=dict(primary_cohort='publication_disjoint_subset',descriptive_cohort='full_expanded_test',primary_metric='publication_weighted_recall',comparisons=COMPARISONS,holm_family='three adaptive contrasts per cohort',bootstrap_repetitions=BOOTSTRAP_REPS,permutation_repetitions=PERMUTATION_REPS),limitations=['Original runner file and embedding vectors lost; recreated runner follows original chat code.','Not all screens are new to our research.','Expanded fold examined by team.','Zero-mean banks differ from Jeff real-mean banks.','One seed and posterior draw.','No matched DepMap comparator.'])
if not (out/'provenance.json').exists(): (out/'provenance.json').write_text(json.dumps(provenance,indent=2))
print('Results directory:',out,flush=True)
def run_campaign(sid,arm):
    rec=screen_by[sid]; pool=pools[sid]; desc=desc_by[sid]; publication=publication_map[sid]
    source=original.source_model(a.checkpoint,sid,desc,DEVICE)
    bank=v1.HistoricalBank(genes=list(genes),residual=residual,mean=zero_mean.copy(),availability=availability,scalar_c=scalar_c,query_publication=publication,donor_publications=donors)
    historical=v1.Recipient('historical_only',source,v1.SourceState(source,desc),bank,sid,draw=DRAW)
    old_weight=v1.INITIAL_HSA_WEIGHT
    try:
        if arm=='HSA': model=historical
        else:
            v1.INITIAL_HSA_WEIGHT=.25 if arm=='Fixed_25' else .75
            model=v1.AdaptiveHSAModel(source=source,historical=historical,adaptive=arm=='AdaptiveHSA')
        acquisition=GreedyFromModel(seed=SEED,epsilon=0)
        cfg=RunConfig(model='amortized_ranker',acq='greedy',batch_size=100,n_steps=10,warm_start_size=0,seed=SEED,model_overrides={},acq_overrides={},metrics=['hits_auc','batch_hits'],universe_genes=pool,max_shortfall_frac=None,persist=False)
        result=run_one_screen(rec,cfg,run_id=f'expanded-{sid}-{arm}',sweep_id='expanded_test_fold',verbose=False,model_obj=model,acq_obj=acquisition)
        history=result.history; assert len(history)==10
        batches=[list(s.acquired_batch or []) for s in history]; assert all(len(batch)==100 for batch in batches)
        picks=[gene for batch in batches for gene in batch]; assert len(picks)==len(set(picks))==1000 and set(picks)<=set(pool)
        hits=int(history[-1].metrics['n_hits']); assert 0<=hits<=rec.total_hits
        recall=hits/rec.total_hits if rec.total_hits>0 else None
        weight=1.0 if arm=='HSA' else float(model.hsa_weight)
        audit=[] if arm=='HSA' else [dict(screen=sid,publication=publication,arm=arm,**entry) for entry in model.audit]
        if arm!='HSA': assert audit
        if arm in ['Fixed_25','Fixed_75']:
            expected_weight=.25 if arm=='Fixed_25' else .75
            assert np.isclose(weight,expected_weight) and all(np.isclose(entry['hsa_weight'],expected_weight) for entry in audit)
        row=dict(screen=sid,publication=publication,arm=arm,n_genes=rec.num_genes,pool_size=len(pool),total_hits=rec.total_hits,hit_group=hit_group(rec.total_hits),hits=hits,recall=recall,picks=len(picks),n_measured=len(picks),n_unknown=0,seed=SEED,posterior_draw=DRAW,final_hsa_weight=weight,previous_publication=publication in previous_publications,round_cumulative_hits=json.dumps([int(s.metrics['n_hits']) for s in history]),picks_sha=hashlib.sha256('\n'.join(picks).encode()).hexdigest()[:16])
    finally: v1.INITIAL_HSA_WEIGHT=old_weight
    return row,audit,batches
rows=[]; audits=[]; TOTAL=len(ids)*len(ARMS); assert TOTAL==584; done=0
for i,sid in enumerate(ids,1):
    print(f'\n===== SCREEN {i}/146: {sid} =====',flush=True)
    for arm in ARMS:
        saved=completed/f'{sid}_{arm}.json'
        if saved.exists():
            payload=json.loads(saved.read_text()); row=payload['row']; audit=payload['audit']
            print('Reusing completed campaign:',arm,flush=True)
        else:
            row,audit,batches=run_campaign(sid,arm)
            tmp=saved.with_suffix('.tmp'); tmp.write_text(json.dumps(dict(row=row,audit=audit,selected_batches=batches),indent=2)); tmp.replace(saved)
        assert row['screen']==sid and row['arm']==arm and row['picks']==1000 and row['n_unknown']==0
        rows.append(row); audits.extend(audit); done+=1
        print(f"[{done}/{TOTAL}] {arm:15s} hits={row['hits']:4d} | recall={row['recall']:.4f} | weight={row['final_hsa_weight']:.3f}",flush=True)
    pd.DataFrame(rows).to_csv(out/'expanded_results.csv',index=False); pd.DataFrame(audits).to_csv(out/'expanded_weight_history.csv',index=False)
df=pd.DataFrame(rows); assert len(df)==584 and not df.duplicated(['screen','arm']).any() and df.groupby('arm').size().eq(146).all() and df.groupby('arm')['picks'].sum().eq(146000).all() and df.groupby('screen').total_hits.nunique().eq(1).all() and df.n_unknown.eq(0).all() and v1.INITIAL_HSA_WEIGHT==.75
print('All 584 campaigns verified.')
def summarize(data):
    summary=data.groupby('arm').agg(screens=('screen','nunique'),publications=('publication','nunique'),hits=('hits','sum'),available_hits=('total_hits','sum'),average_recall=('recall','mean'),recall_defined_screens=('recall','count'),picks=('picks','sum'))
    summary['total_recall_pct']=100*summary.hits/summary.available_hits; summary['average_recall_pct']=100*summary.average_recall
    summary['publication_recall_pct']=100*data.dropna(subset=['recall']).groupby(['publication','arm']).recall.mean().unstack().mean()
    summary['additional_hits_vs_HSA']=summary.hits-summary.loc['HSA','hits']; summary['average_recall_delta_vs_HSA_pp']=summary.average_recall_pct-summary.loc['HSA','average_recall_pct']
    return summary
analyses=[('full_expanded_test',df),('publication_disjoint_subset',df[~df.previous_publication].copy())]
for label,data in analyses:
    summary=summarize(data); summary.to_csv(out/f'{label}_method_summary.csv'); print('\n',label,summary.round(4).to_string())
    table=summary[['total_recall_pct','average_recall_pct']].copy()
    for group in ['<50','50-199','200-499','500+']:
        subset=data[data.hit_group==group]
        if subset.empty: continue
        counts=subset.groupby('arm').agg(hits=('hits','sum'),total_hits=('total_hits','sum')); n=subset.screen.nunique(); table[f'{group} ({n})']=100*counts.hits/counts.total_hits.replace(0,np.nan)
    table=table.reindex(ARMS); table.to_csv(out/f'{label}_recall_table.csv'); print(table.round(2).to_string())
def sign_flip(values):
    values=np.asarray(values,dtype=float); assert len(values)>0; observed=abs(values.sum())
    if len(values)<=18:
        extreme=0; count=0
        for signs in itertools.product([-1,1],repeat=len(values)):
            extreme+=int(abs(np.dot(values,signs))>=observed-1e-10); count+=1
        return extreme/count,'exact',count
    rng=np.random.default_rng(52341); extreme=0; remaining=PERMUTATION_REPS
    while remaining:
        n=min(10000,remaining); signs=rng.integers(0,2,size=(n,len(values)),dtype=np.int8)*2-1; statistics=np.abs(signs@values); extreme+=int((statistics>=observed-1e-10).sum()); remaining-=n
    return (extreme+1)/(PERMUTATION_REPS+1),'monte_carlo',PERMUTATION_REPS
def holm_adjust(pvalues):
    pvalues=np.asarray(pvalues,dtype=float); order=np.argsort(pvalues); ranked=pvalues[order]; adjusted=np.minimum(1.,np.maximum.accumulate((len(ranked)-np.arange(len(ranked)))*ranked)); result=np.empty_like(adjusted); result[order]=adjusted; return result
def analyze(data,arm_a,arm_b,label):
    recall=data.dropna(subset=['recall']).pivot(index=['publication','screen'],columns='arm',values='recall'); assert not recall.isna().any().any()
    hits=data.pivot(index=['publication','screen'],columns='arm',values='hits'); delta=(recall[arm_a]-recall[arm_b])*100
    publication_delta=delta.groupby(level='publication').mean(); publication_sum=delta.groupby(level='publication').sum(); publication_count=delta.groupby(level='publication').size(); values=publication_delta.to_numpy()
    rng=np.random.default_rng(52341); sampled=rng.integers(0,len(values),size=(BOOTSTRAP_REPS,len(values)))
    publication_boot=values[sampled].mean(axis=1); screen_boot=publication_sum.to_numpy()[sampled].sum(axis=1)/publication_count.to_numpy()[sampled].sum(axis=1)
    pub_ci=np.quantile(publication_boot,[.025,.975]); screen_ci=np.quantile(screen_boot,[.025,.975]); p_pub,test_type,n_perm=sign_flip(values); p_screen,_,_=sign_flip(publication_sum.to_numpy())
    return dict(analysis=label,method_a=arm_a,method_b=arm_b,screens=len(delta),publications=len(values),additional_hits=int((hits[arm_a]-hits[arm_b]).sum()),average_recall_delta_pp=float(delta.mean()),publication_recall_delta_pp=float(publication_delta.mean()),screen_wins=int((delta>1e-12).sum()),screen_ties=int((delta.abs()<=1e-12).sum()),screen_losses=int((delta< -1e-12).sum()),publication_wins=int((publication_delta>1e-12).sum()),publication_ties=int((publication_delta.abs()<=1e-12).sum()),publication_losses=int((publication_delta< -1e-12).sum()),p_publication=p_pub,p_screen_clustered=p_screen,test_type=test_type,permutations=n_perm,publication_ci_lower_pp=float(pub_ci[0]),publication_ci_upper_pp=float(pub_ci[1]),screen_ci_lower_pp=float(screen_ci[0]),screen_ci_upper_pp=float(screen_ci[1]))
stats=pd.DataFrame([analyze(data,x,y,label) for label,data in analyses for x,y in COMPARISONS]); stats['p_publication_holm']=stats.groupby('analysis').p_publication.transform(holm_adjust); stats['p_screen_holm']=stats.groupby('analysis').p_screen_clustered.transform(holm_adjust)
stats.to_csv(out/'expanded_statistics.csv',index=False); print(stats.round(4).to_string(index=False))
for label,data in analyses:
    screen_table=data.pivot(index=['publication','screen'],columns='arm',values='recall')
    for arm,name in [('HSA','HSA'),('Fixed_25','Fixed25'),('Fixed_75','Fixed75')]: screen_table[f'Adaptive_minus_{name}_pp']=(screen_table.AdaptiveHSA-screen_table[arm])*100
    screen_table.to_csv(out/f'{label}_screen_comparison.csv'); screen_table.groupby(level='publication').mean().to_csv(out/f'{label}_publication_comparison.csv')
print('EXPANDED TEST FOLD COMPLETE'); print('Results saved to:',out,flush=True)
