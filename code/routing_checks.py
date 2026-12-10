from pathlib import Path
from collections import defaultdict
import itertools,json,math
ROOT=Path(__file__).resolve().parents[1]
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def rows(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()]

def routing():
    from reviewer_additions import analyze
    result=analyze(ROOT);assert result==read(ROOT/'ADDITIONAL_ANALYSIS.json')
    gpu=ROOT/'experiments/teacher_revision_20261208/gpu_result_v3/taimma_gpu_results/records.jsonl';rr=rows(gpu)
    assert len(rr)==5760 and len({(x['request_id'],x['panel_id'],x['decoding_seed']) for x in rr})==5760
    for r in rr:
        assert r['status']=='ok' and r['route']==r['label_map'][r['choice']]
        raw=r['raw_choice_logits'];ex=[math.exp((v-max(raw))/.7) for v in raw];pr=[v/sum(ex) for v in ex];candidates=[]
        for order in itertools.permutations(range(3)):
            if any(pr[order[i]]+1e-7<pr[order[i+1]] for i in range(2)):continue
            mass=0;filtered=[0.]*3
            for j in order:
                if mass<.9:filtered[j]=pr[j]
                mass+=pr[j]
            candidates.append([v/sum(filtered) for v in filtered])
        assert any(max(abs(a-b) for a,b in zip(x,r['top_p_choice_probabilities']))<2e-6 for x in candidates)
    q=read(ROOT/'data/qwen_small_calls.json');sm=read(ROOT/'data/smol_small_calls.json');groups=defaultdict(list);sg=defaultdict(list)
    for r in q:groups[r['id'],r['tolerance']].append(r)
    for r in sm:sg[r['id'],r['tolerance']].append(r)
    assert len(groups)==len(sg)==32
    assert all(len({x['choice'] for x in v})>1 and len({x['route'] for x in v})>1 for v in groups.values())
    assert all(len(v)==4 and {x['choice'] for x in v}=={'A'} and len({x['route'] for x in v})==2 for v in sg.values())
    result['small_models']={'Qwen_token_change_requests':32,'Qwen_route_change_requests':32,'Smol_token_change_requests':0,'Smol_route_change_requests':32};return result
