"""Public-output verification, with optional external-certificate verification.

Default PASS_PUBLIC_SCOPE does not validate geometry. Per-disk certificate
bodies and input geometry are intentionally not included in this distribution.
"""
from pathlib import Path
from collections import Counter,defaultdict
import argparse,csv,hashlib,json,math,statistics,sys
ROOT=Path(__file__).resolve().parent;G=1<<40
sys.path[:0]=[str(ROOT/'code'),str(ROOT/'LLM_Certified_Packing_Duong/code')]
from stat_math import critical_t,t_two_sided

def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def rows(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def public_outputs():
    ledger=list(csv.DictReader((ROOT/'experiments/peak_guard_confirmation/per_case.csv').open(encoding='utf-8-sig')));paired=read(ROOT/'paired_analysis_input.json');index=rows(ROOT/'experiments/peak_guard_confirmation/cases.jsonl')
    assert len(ledger)==len(paired)==len(index)==1024
    strata=defaultdict(list);counts=Counter();open_cases=[];baseclosed=0
    for r,s,e in zip(ledger,paired,index):
        assert r['id']==s['id']==e['id'] and int(r['stratum'])==s['stratum']
        peak,guard=int(r['peak']),int(r['guard']);assert (peak,guard)==(s['peak'],s['guard'])
        assert peak in (0,1) and guard in (0,1);counts[peak,guard]+=1;strata[s['stratum']].append(peak-guard)
        if s['initially_open']:open_cases.append(s)
        else:baseclosed+=1;assert peak==guard==1
    assert counts==Counter({(1,1):895,(1,0):30,(0,1):1,(0,0):98}) and baseclosed==443
    assert len(strata)==16 and all(len(v)==64 for v in strata.values())
    delta=statistics.mean(statistics.mean(v) for v in strata.values());vh=[statistics.variance(v)/(16**2*64) for v in strata.values()];se=math.sqrt(sum(vh));critical=critical_t(63)
    primary={'N':1024,'peak_closed':925,'guard_closed':896,'baseline_closed':443,'delta':delta,'SE':se,'df':63,'CI95':[delta-critical*se,delta+critical*se],'p_two_sided':t_two_sided(delta/se,63)}
    assert abs(delta-.0283203125)<1e-14 and abs(primary['p_two_sided']-1.2483417279239984e-6)<1e-13
    ocp=sum(x['peak'] for x in open_cases);ocg=sum(x['guard'] for x in open_cases);assert (len(open_cases),ocp,ocg)==(581,482,453)
    df=sum(vh)**2/sum(v*v/63 for v in vh);tc=critical_t(df)
    pre=ledger[:924];plus=sum(int(x['peak'])==1 and int(x['guard'])==0 for x in pre);minus=sum(int(x['peak'])==0 and int(x['guard'])==1 for x in pre);assert (plus,minus)==(24,1)
    secondary={'conditional_cases':581,'conditional_peak':ocp,'conditional_guard':ocg,'conditional_delta':(ocp-ocg)/581,'Welch_Satterthwaite_df':df,'Welch_Satterthwaite_CI95':[delta-tc*se,delta+tc*se],'pre_R1_N':924,'pre_R1_delta':(plus-minus)/924,'pre_R1_exact_sign_p':2*sum(math.comb(25,k) for k in range(2))/2**25,'bootstrap_recomputed_in_this_default_command':False,'bootstrap_command':'python -B secondary_sensitivity.py --root . --output ../secondary_results','scope':'Post hoc summaries, not replacement primary inference'}
    saved=read(ROOT/'SECONDARY_ANALYSIS.json');assert abs(secondary['conditional_delta']-saved['conditional']['delta'])<1e-14;assert abs(df-saved['Welch_Satterthwaite']['df'])<1e-8
    originalcfg=ROOT/'protocols/ORIGINAL_CONFIRMATION_CONFIG.json';design=read(ROOT/'protocols/PRIMARY_DESIGN.json');assert sha(originalcfg)==design['original_config_sha256'];assert design['N']==1024 and design['reference_df']==63
    amend=read(ROOT/'protocols/R1_AMENDMENT.json');retained=ROOT/'protocols/PRE_R1_INDEX.jsonl';assert sha(retained)==amend['retained_output_index_sha256'];assert rows(retained)==index[:924]
    fixed=read(ROOT/'summaries/fixed_query_bounds.json')['results'];assert len(fixed)==31
    for x in fixed:assert (x['U_units']-x['M_upper_units'])*10**6>2*G and x['winner_lower_units']>x['M_upper_units']
    continuous=read(ROOT/'summaries/continuous_bounds.json')['results'];assert len(continuous)==5
    for x in continuous:assert (x['old_upper_units']-x['continuous_upper_units'])*10**6>2*G
    assert sum((x['continuous_upper_units']-x['dense_lower_units'])*10**6<=2*G for x in continuous)==4
    import routing_checks
    routing_checks.ROOT=ROOT;llm=routing_checks.routing()
    return {'primary':primary,'secondary':secondary,'R1_retained_index_rows_checked':924,'fixed_query_recorded_bound_arithmetic_cases':31,'continuous_recorded_bound_arithmetic_cases':5,'recorded_tightened_closures':4,'routing':llm,'geometric_certificates_checked':0,'interpretation':'Consistency of recorded numerical outcomes and aggregate bounds, not certificate feasibility or continuous-domain validity'}

def external(evidence,inputs,development_inputs):
    pins=read(ROOT/'config/external_evidence_pins.json')['files']
    for n,digest in pins.items():assert sha(evidence/n)==digest,'External evidence hash mismatch: '+n
    manifest=read(inputs/'confirmation_manifest.json');schedule=read(ROOT/'config/case_schedule.json');assert len(manifest['cases'])==len(schedule)==1024;geometry={}
    for c,s in zip(manifest['cases'],schedule):
        assert c['id']==s['id'];digest=hashlib.sha256(json.dumps([G,c['origin'],c['targets']],sort_keys=True,separators=(',',':')).encode()).hexdigest();assert digest==s['geometry_sha256'];geometry[c['id']]=c
    import external_certificate_checks as ex
    ex.ROOT=evidence;conf,recs=ex.confirmation(geometry);fixed=ex.fixed_queries(recs,geometry)
    dev=ex.development(development_inputs) if development_inputs else {'status':'NOT_RUN_REQUIRES_EXTERNAL_DEVELOPMENT_INPUTS'}
    return {'confirmation':conf,'fixed_queries':fixed,'development':dev,'scope':'Geometric checking of separately supplied original saved certificates, not producer or inference reruns'}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--evidence',type=Path);p.add_argument('--inputs',type=Path);p.add_argument('--development-inputs',type=Path);p.add_argument('--output',type=Path,default=ROOT/'REPLAY_RESULT.json');a=p.parse_args()
    if bool(a.evidence)!=bool(a.inputs):p.error('--evidence and --inputs must be supplied together')
    if a.development_inputs and not a.evidence:p.error('--development-inputs also requires --evidence and --inputs')
    hashes=read(ROOT/'FILE_HASHES.json')
    for n,d in hashes.items():assert sha(ROOT/n)==d,n
    public=public_outputs();geo=external(a.evidence,a.inputs,a.development_inputs) if a.evidence else {'status':'NOT_RUN_REQUIRES_EXTERNAL_CERTIFICATES_AND_GEOMETRY'}
    for n,d in hashes.items():assert sha(ROOT/n)==d,'Input changed: '+n
    status='PASS_COMPLETE_SAVED_CERTIFICATE_SCOPE' if a.evidence and a.development_inputs else ('PASS_EXTERNAL_CONFIRMATION_SCOPE' if a.evidence else 'PASS_PUBLIC_SCOPE')
    result={'status':status,'delivery_files_checked':len(hashes),'public_output_verification':public,'external_input_geometric_verification':geo,'full_geometric_verification_completed':bool(a.evidence and a.development_inputs),'all_delivery_inputs_unchanged_after_replay':True,'solver_calls':0,'LLM_inference_calls':0,'scope_note':'Default checks stored public outputs, primary/sensitivity statistics, R1 provenance, aggregate-bound arithmetic and routing records. It does not verify geometry. Certificate bodies and geometry are external prerequisites. No mode reruns scientific optimization or LLM inference.'}
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
