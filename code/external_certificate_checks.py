"""Saved-certificate checks using external evidence and geometry, unchanged functions."""
from pathlib import Path
from fractions import Fraction
from collections import Counter,defaultdict
import csv,hashlib,importlib.util,itertools,json,math,shutil,statistics,subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parents[1]
G=1<<40
sys.path[:0]=[str(ROOT/'code'),str(ROOT/'LLM_Certified_Packing_Duong/code')]
import checker as c
from stat_math import critical_t,t_two_sided

def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))

def rows(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()]

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def closed(lo,hi):return (hi-lo)*10**6<=2*G

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def confirmation(geometry):
    folder=ROOT/'experiments/peak_guard_confirmation';index=rows(folder/'cases.jsonl');ledger=list(csv.DictReader((folder/'per_case.csv').open(encoding='utf-8-sig')))
    assert len(index)==len(ledger)==1024
    counts=Counter();strata=defaultdict(list);baseclosed=probes=full=points=0;records={}
    for row,e in zip(ledger,index):
        f=folder/e['proof_file'];assert sha(f)==e['proof_sha256'];r=read(f);assert r['id']==e['id']==row['id'];records[r['id']]=r
        lo,hi=r['base_proof']['lo2'],r['base_proof']['hi2'];assert lo<=hi and r['baseline_closed']==closed(lo,hi);baseclosed+=r['baseline_closed']
        if geometry is not None:
            case=geometry[r['id']];assert case['n']==r['n'];assert c.verify_case(case['origin'],case['targets'],r['base_proof'],G)==(lo,hi);full+=1
        yy={}
        for arm in ['peak','guard']:
            a=r['arms'][arm];al,au=a['proof']['lo2'],a['proof']['hi2'];assert a['proof']['leaves']==r['base_proof']['leaves'] and au==hi
            assert a['assignments']==len(a['probes'])==r['active_leaves']==int(row[arm+'_assignments'])
            assert al==max([lo]+[v['value_units'] for v in a['probes']]);yy[arm]=int(closed(al,au));assert yy[arm]==a['closed']==int(row[arm])
            if geometry is not None:
                assert c.verify_case(case['origin'],case['targets'],a['proof'],G)==(al,au);full+=1
                for v in a['probes']:
                    coords=c.at(case['origin'],case['targets'][v['segment']],v['index'],v['depth']);assert c.verify_point(coords,v['radii'],G)==v['value_units'];points+=1
        probes+=r['active_leaves'];counts[yy['peak'],yy['guard']]+=1;strata[int(row['stratum'])].append(yy['peak']-yy['guard'])
    assert counts==Counter({(1,1):895,(1,0):30,(0,1):1,(0,0):98}) and baseclosed==443 and probes==629
    assert len(strata)==16 and all(len(v)==64 for v in strata.values())
    delta=statistics.mean(statistics.mean(v) for v in strata.values());se=math.sqrt(sum(statistics.variance(v)/64 for v in strata.values())/256)
    crit=critical_t(63);ci=[delta-crit*se,delta+crit*se];p=t_two_sided(delta/se,63)
    assert abs(delta-.0283203125)<1e-14 and abs(p-1.2483417279239984e-6)<1e-13
    assert max(abs(a-b) for a,b in zip(ci,[.017765222622454155,.038875402377545845]))<1e-12
    return {'pairs':1024,'peak_closed':925,'guard_closed':896,'baseline_closed':baseclosed,'delta':delta,'se':se,'df':63,'ci95':ci,'p_two_sided':p,'probe_assignments_per_arm':probes,'full_proofs_geometrically_checked':full,'probe_witnesses_geometrically_checked':points},records

def fixed_queries(records,geometry):
    folder=ROOT/'experiments/counterfactual_31_20261208';sel=read(folder/'selection.json')['cases'];certs={(x['case_id'],x['arm'],x['ordinal']):x for x in rows(folder/'certificates.jsonl')};assert len(certs)==64
    discord=[r['id'] for r in records.values() if r['arms']['peak']['closed']!=r['arms']['guard']['closed']];assert [x['id'] for x in sel]==discord and len(discord)==31
    from point_diagnosis import plans,check_point
    used=set();geometric=0
    for s in sel:
        r=records[s['id']];lo=r['base_proof']['lo2'];hi=r['base_proof']['hi2'];upper={}
        if geometry is not None:assert plans(geometry[s['id']],r['base_proof'])==r['plans']==s['plans']
        for arm in ['peak','guard']:
            values=[];assert r['arms'][arm]['probes']==s['probes'][arm]
            for j,(probe,plan) in enumerate(zip(r['arms'][arm]['probes'],r['plans'])):
                key=(s['id'],arm,j);assert key not in used;used.add(key);cert=certs[key]
                for k in ['leaf_id','segment','index','depth','value_units','radii']:assert cert[k]==probe[k]
                assert probe['local_index']==plan[arm+'_index'] and probe['index']==plan['leaf_index']*(1<<plan['bits'])+probe['local_index']
                if geometry is not None:assert check_point(cert,probe,geometry[s['id']])==cert['upper_units'];geometric+=1
                values.append(cert['upper_units'])
            upper[arm]=max([lo]+values)
        loser='guard' if s['winner']=='peak' else 'peak';M=upper[loser];assert (hi-M)*10**6>2*G and r['arms'][s['winner']]['proof']['lo2']>M
    assert used==set(certs)
    return {'discordant_pairs':31,'point_records':64,'point_certificates_geometrically_checked':geometric,'public_only_scope':'Arithmetic of recorded bounds and query identities. Feasibility and upper-bound validity require external geometry.'}

def development(inputs):
    pins=read(ROOT/'config/development_input_pins.json');geometry={}
    for panel,name in [('original','declared_cases.json'),('dense','dense_manifest.json'),('transfer','probe_transfer_manifest.json')]:
        path=inputs/name;assert sha(path)==pins[name],name
        for x in read(path)['cases']:geometry[panel,x['id']]=x
    ledger=ROOT/'experiments/novelty_pilot/full/points.jsonl';summary=read(ROOT/'experiments/novelty_pilot/full/summary.json');assert sha(ledger)==summary['certificates_sha256'];seen=set()
    for x in rows(ledger):
        case=geometry[x['panel'],x['case']];coords=c.at(case['origin'],case['targets'][x['segment']],x['index'],x['depth']);lo=c.verify_point(coords,x['radii'],G);up,_=c.chord_endpoints(coords,coords,x['permutation'],x['caps'],G)
        assert (lo,up)==(x['lower'],x['upper']) and 0<=up-lo<=2*case['n'];key=x['panel'],x['case'],x['segment'],x['depth'],x['index'];assert key not in seen;seen.add(key)
    assert len(seen)==13515
    with tempfile.TemporaryDirectory(prefix='taimma-continuous-') as tmp:
        dest=Path(tmp)
        names=['LLM_Certified_Packing_Duong/code/checker.py','LLM_Certified_Packing_Duong/results/interior_refinement_proofs.jsonl','experiments/novelty_pilot/full/points.jsonl','experiments/novelty_pilot/full/summary.json','review_taimma/continuous_upper_audit.py','review_taimma/continuous_upper_audit.json']
        for n in names:
            f=dest/n;f.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/n,f)
        for name in pins:
            f=dest/'LLM_Certified_Packing_Duong/data'/name;f.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(inputs/name,f)
        v=subprocess.run([sys.executable,'-B','review_taimma/continuous_upper_audit.py'],cwd=dest,capture_output=True,text=True);assert v.returncode==0,v.stderr
        fresh=read(dest/'review_taimma/continuous_upper_audit.json');assert fresh['results']==read(ROOT/'review_taimma/continuous_upper_audit.json')['results'];assert len(fresh['results'])==5
    return {'point_enclosures_geometrically_checked':13515,'continuous_obstructions':5,'tightened_brackets_closed':sum(x['refined_closed'] for x in fresh['results'])}
