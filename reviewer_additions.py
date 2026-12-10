"""Derived descriptive R1 counts and pre/post-nucleus TV; no inference/solver."""
from pathlib import Path
from collections import Counter,defaultdict
import itertools,json,math,statistics,csv
def analyze(root):
    root=Path(root);p=root/'experiments/peak_guard_confirmation'
    entries=list(csv.DictReader((p/'per_case.csv').open(encoding='utf-8-sig')))
    counts={}
    for name,subset in [('pre_R1_924',entries[:924]),('R1_100',entries[924:])]:
        c=Counter((bool(int(r['peak'])),bool(int(r['guard']))) for r in subset)
        counts[name]={'N':len(subset),'both':c[True,True],'peak_only':c[True,False],'guard_only':c[False,True],'neither':c[False,False]}
    gpu=root/'experiments/teacher_revision_20261208/gpu_result_v3/taimma_gpu_results/records.jsonl'
    groups=defaultdict(list);cross=defaultdict(list);maxerr=0
    for l in gpu.read_text().splitlines():
        r=json.loads(l);raw=r['raw_choice_logits'];ex=[math.exp((x-max(raw))/.7) for x in raw];probs=[x/sum(ex) for x in ex]
        maxerr=max(maxerr,max(abs(a-b) for a,b in zip(probs,r['temperature_choice_probabilities'])))
        pre={r['label_map'][k]:probs[i] for i,k in enumerate('ABC')}
        post={r['label_map'][k]:r['top_p_choice_probabilities'][i] for i,k in enumerate('ABC')}
        groups[r['request_id'],r['decoding_seed']].append((r,pre,post));cross[r['request_id'],r['panel_id']].append(pre)
    assert len(groups)==160 and all(len(v)==36 for v in groups.values()) and maxerr<2e-6
    tv=lambda a,b:.5*sum(abs(a[k]-b[k]) for k in a)
    summaries=defaultdict(list)
    for obs in groups.values():
        local=defaultdict(list)
        for (a,ap,aq),(b,bp,bq) in itertools.combinations(obs,2):
            if tuple(a['label_map'][k] for k in a['description_order'])==tuple(b['label_map'][k] for k in b['description_order']):
                local['label_pre'].append(tv(ap,bp));local['label_post'].append(tv(aq,bq))
            if a['label_map']==b['label_map']:
                local['order_pre'].append(tv(ap,bp));local['order_post'].append(tv(aq,bq))
        for k,v in local.items():assert len(v)==90;summaries[k].append(statistics.mean(v))
    return {'scope':'Descriptive secondary summaries only; no separate pre/post-R1 hypothesis tests; no new solver/model calls',
        'R1_counts':counts,'TV':{k:statistics.mean(v) for k,v in summaries.items()},
        'TV_probability_source':'Pre: recomputed float64 softmax of saved restricted A/B/C logits at T=.7; post: logged float32 nucleus-normalized probabilities. Both remapped to semantic routes before 90-pair within-request/seed averaging, then 160-group equal averaging.',
        'pre_probability_max_abs_difference_vs_logged_float32':maxerr,
        'max_same_prompt_cross_seed_pre_TV':max(tv(a,b) for obs in cross.values() for a,b in itertools.combinations(obs,2)),
        'calls':5760,'request_seed_groups':160}
if __name__=='__main__':
    import sys
    r=analyze(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2])
    print(json.dumps(r,indent=2))
