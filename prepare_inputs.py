"""Restore confirmation geometry locally from separately supplied pinned sources.

No solver calls. No source data is bundled. Generated inputs must stay outside
the clean distribution. Downloading or supplying material remains subject to
its source terms; this command does not grant any rights.
"""
from pathlib import Path
import argparse,hashlib,json,sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'code'))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources',type=Path,required=True,help='Directory containing the four separately obtained packomania_N.txt files')
    p.add_argument('--output',type=Path,required=True,help='External directory for generated confirmation_manifest.json')
    args=p.parse_args();out=args.output.resolve()
    if out==ROOT or out.is_relative_to(ROOT):p.error('Generated coordinate inputs must be outside this distribution')
    import numpy as np
    from pgnew_generator import make_case,validate
    pins=json.loads((ROOT/'config/source_pins.json').read_text())
    raw={}
    for n,source in pins.items():
        f=args.sources/('packomania_'+n+'.txt')
        if not f.is_file():raise FileNotFoundError('Required external source: '+str(f))
        if hashlib.sha256(f.read_bytes()).hexdigest()!=source['sha256']:raise ValueError('External source hash mismatch: '+n)
        rows=np.asarray([list(map(float,l.split())) for l in f.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')])
        assert rows.shape[0]==int(n) and rows.shape[1] in (3,4)
        centers=rows[:,-3:-1]+.5;assert centers.shape==(int(n),2) and np.all((centers>=0)&(centers<=1))
        raw[int(n)]=(centers,source['sha256'])
    cfg=json.loads((ROOT/'config/generation.json').read_text());schedule=json.loads((ROOT/'config/case_schedule.json').read_text());cases=[]
    for row in schedule:
        c=make_case(row['family'],row['n'],row['seed'],row['stratum'],row['replicate'],cfg,raw);validate(c,cfg)
        digest=hashlib.sha256(json.dumps([cfg['grid'],c['origin'],c['targets']],sort_keys=True,separators=(',',':')).encode()).hexdigest()
        assert digest==row['geometry_sha256'],'Geometry differs from original: '+row['id']
        c['geometry_sha256']=digest;cases.append(c)
    assert len(cases)==1024
    out.mkdir(parents=True,exist_ok=True);target=out/'confirmation_manifest.json'
    if target.exists():raise FileExistsError('Refusing to overwrite existing external manifest: '+str(target))
    target.write_text(json.dumps({'scale':cfg['grid'],'cases':cases},separators=(',',':'))+'\n',encoding='utf-8')
    print(json.dumps({'status':'PASS','cases_regenerated':len(cases),'every_geometry_hash_matches_original':True,'numpy_version':np.__version__,'output':str(target),'solver_calls':0}))

if __name__=='__main__':main()
