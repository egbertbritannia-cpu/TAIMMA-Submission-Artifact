from pathlib import Path
import json,csv,sys,hashlib,math,importlib.util,collections
import argparse
parser=argparse.ArgumentParser(description='Post hoc sensitivity analysis from saved paired records. No new solver or inference calls.')
parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
parser.add_argument('--output',type=Path,default=Path('secondary_replay'))
args=parser.parse_args();R=args.root.resolve();H=args.output.resolve();H.mkdir(parents=True,exist_ok=True)
import numpy as np
spec=importlib.util.spec_from_file_location('locked_design',R/'experiments/peak_guard_confirmation/design.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
rows=list(csv.DictReader((R/'experiments/peak_guard_confirmation/per_case.csv').open(encoding='utf-8-sig')))
index=[json.loads(x) for x in (R/'experiments/peak_guard_confirmation/cases.jsonl').read_text().splitlines()]
exported={x['id']:x for x in json.loads((R/'paired_analysis_input.json').read_text())}
groups=[[] for _ in range(16)];baseclosed=0;sample=[]
for row,idx in zip(rows,index):
 assert row['id']==idx['id']
 o=bool(exported[row['id']]['initially_open']);baseclosed+=not o
 d=int(row['peak'])-int(row['guard']);assert o or d==0
 groups[int(row['stratum'])].append((int(o),d))
 sample.append({'id':row['id'],'stratum':int(row['stratum']),'initially_open':o,'peak':int(row['peak']),'guard':int(row['guard'])})
assert baseclosed==443 and all(len(g)==64 for g in groups)
mh=np.array([np.mean([d for o,d in g]) for g in groups]);s2=np.array([np.var([d for o,d in g],ddof=1) for g in groups]);vh=s2/(16**2*64)
delta=float(mh.mean());variance=float(vh.sum());df=float(variance**2/np.sum(vh**2/63));critical=mod.critical_t(df)
ws={'df':df,'delta':delta,'se':variance**.5,'ci95':[delta-critical*variance**.5,delta+critical*variance**.5],'p_two_sided':mod.t_two_sided(delta/variance**.5,df),'zero_variance_strata':int(sum(s2==0))}
rng=np.random.default_rng(20261210);B=20000;nets=np.zeros(B);den=np.zeros(B)
for g in groups:
 cats=collections.Counter(g);cells=list(cats);draws=rng.multinomial(64,[cats[k]/64 for k in cells],size=B)
 nets+=draws@np.array([k[1] for k in cells]);den+=draws@np.array([k[0] for k in cells])
assert np.all(den>0)
boot=nets/den;openrows=[x for x in sample if x['initially_open']]
conditional={'status':'POST_HOC_SECONDARY','estimand':'E[D | baseline initially open] under the original equally weighted 16-stratum PG-NEW-v1 distribution','estimator':'sum_h mean_h(D) / sum_h mean_h(O), equal original stratum sample sizes, equals 29/581','open_cases':len(openrows),'peak_closed':sum(x['peak'] for x in openrows),'guard_closed':sum(x['guard'] for x in openrows),'delta':29/581,'bootstrap':'20,000 paired stratified multinomial resamples of all 64 original case records in each of 16 strata, preserving (O,D), recomputing ratio each draw','seed':20261210,'replicates':B,'percentile_ci95':np.quantile(boot,[.025,.975]).tolist(),'zero_open_draws':0,'does_not_replace_primary':True}
assert conditional['open_cases']==581 and conditional['peak_closed']==482 and conditional['guard_closed']==453
pre=rows[:924];plus=sum(int(x['peak'])==1 and int(x['guard'])==0 for x in pre);minus=sum(int(x['peak'])==0 and int(x['guard'])==1 for x in pre)
sign=2*sum(math.comb(plus+minus,k) for k in range(min(plus,minus)+1))/2**(plus+minus)
pres={'N':924,'peak_only':plus,'guard_only':minus,'net':plus-minus,'descriptive_pooled_delta':(plus-minus)/924,'exact_two_sided_sign_p':min(1,sign),'nonrandom_ordered_subset':True,'not_independent_confirmation':True}
assert plus==24 and minus==1
files=['model_routing.json','model_routing_swapped.json','model_routing_reverse.json','model_routing_swapped_reverse.json']
q=[json.loads((R/'LLM_Certified_Packing_Duong/results'/n).read_text())['records'] for n in files]
qmap={}
for i,recs in enumerate(q):
 for x in recs:
  key=x['id'],x['tolerance'];route=('tolerance_route' if x['choice']==('A' if i in [0,2] else 'B') else 'bank12');qmap.setdefault(key,[]).append((x['choice'],route))
sm=json.loads((R/'experiments/novelty_pilot/model_calls.json').read_text());assert len(sm['records'])==128 and all(x['choice']=='A' for x in sm['records'])
smmap={}
for x in sm['records']:
 smmap.setdefault((x['id'],x['tolerance']),[]).append((x['choice'],x['route']))
assert len(smmap)==32 and all(len(x)==4 for x in smmap.values())
assert all(len({x[0] for x in a})==1 and len({x[1] for x in a})==2 for a in smmap.values())
llm={'Qwen_0_5B' :{'calls':sum(map(len,q)),'requests':len(qmap),'token_changes':sum(len({v[0] for v in a})>1 for a in qmap.values()),'semantic_route_changes':sum(len({v[1] for v in a})>1 for a in qmap.values()),'token_counts_per_panel':[dict(collections.Counter(x['choice'] for x in a)) for a in q]},'Smol_360M':{'calls':128,'all_tokens':'A','constant_token':True,'semantic_routes_vary_with_label_mapping':True}}
prompt=q[0][0]['prompt'];(H/'representative_prompt.txt').write_text(prompt,encoding='utf-8')
res={'conditional':conditional,'pre_R1':pres,'Welch_Satterthwaite':ws,'locked_primary_unchanged':True,'new_solver_calls':0,'new_inference_calls':0,'LLM':llm,'source_hashes':{p.relative_to(R).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in [R/'experiments/peak_guard_confirmation/per_case.csv',R/'experiments/peak_guard_confirmation/analysis.json']}}
(H/'SECONDARY_ANALYSIS.json').write_text(json.dumps(res,indent=2)+'\n')
(H/'paired_analysis_input.json').write_text(json.dumps(sample,separators=(',',':'))+'\n')
print(json.dumps(res,indent=2))
