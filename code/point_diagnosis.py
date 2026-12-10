"""Original fixed-query plan and point-certificate checks, unchanged functions."""
from fractions import Fraction
from math import isqrt
import checker as c
G=1<<40

def plans(case,base):
    result=[]
    for leaf_id,(seg,depth,index,upper,bank) in enumerate(base['leaves']):
        if (upper-base['lo2'])*10**6<=2*G:continue
        left,right=[c.at(case['origin'],case['targets'][seg],j,depth) for j in [index,index+1]]
        q,_=c.envelope_peak([c.chord_endpoints(left,right,p,codes,G) for p,codes in bank]);bits=min(8,20-depth)
        assert bits>0;den=1<<bits
        def quant(v):return max(1,min(den-1,round(v*den)))
        guard=q if Fraction(1,16)<=q<=Fraction(15,16) else Fraction(1,2)
        result.append(dict(leaf_id=leaf_id,segment=seg,leaf_depth=depth,leaf_index=index,bits=bits,q=str(q),peak_index=quant(q),guard_index=quant(guard)))
    return result

def check_point(cert,point,case):
    for field in ['leaf_id','segment','index','depth','value_units','radii']:assert cert[field]==point[field],field
    coords=c.at(case['origin'],case['targets'][point['segment']],point['index'],point['depth'])
    lower=c.verify_point(coords,cert['radii'],G);assert lower==cert['value_units']
    uppers=c.chord_endpoints(coords,coords,cert['permutation'],cert['cap_codes'],G)
    assert uppers[0]==uppers[1]==cert['upper_units']
    # Independently reconstruct rounded-down cost of the recorded permutation.
    down=0
    for i,(j,code) in enumerate(zip(cert['permutation'],cert['cap_codes'])):
        if i!=j:
            assert code==-1
            down+=isqrt(sum((u-v)**2 for u,v in zip(coords[i],coords[j])))
        elif 0<=code<4:
            x,y=coords[i];down+=2*[x,y,G-x,G-y][code]
        else:
            k=code-4;assert 0<=k<len(coords) and k!=i
            down+=2*isqrt(sum((u-v)**2 for u,v in zip(coords[i],coords[k])))
    assert down==lower
    assert 0<=cert['upper_units']-lower<=2*case['n']
    return cert['upper_units']
