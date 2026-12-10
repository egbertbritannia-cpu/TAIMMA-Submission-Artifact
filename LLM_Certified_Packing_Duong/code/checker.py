"""Standalone proof checker. Uses only Python integers and rational path coverage."""

from fractions import Fraction
from itertools import combinations
from math import isqrt


def require(valid, message):
    if not valid:
        raise ValueError(message)


def read_centers(x, scale):
    require(len(x)>0 and all(len(p)==2 and all(type(v) is int and 0<=v<=scale for v in p) for p in x),'bad centers')
    return x


def verify_point(centers, radius2, scale):
    c = read_centers(centers,scale)
    require(len(c)==len(radius2),'radius shape')
    for i,(x,y) in enumerate(c):
        r = radius2[i]
        require(type(r) is int and 0<=r<=2*min(x,y,scale-x,scale-y),'outside walls')
        for j,(xx,yy) in enumerate(c[:i]):
            require((r+radius2[j])**2 <= 4*((x-xx)**2+(y-yy)**2),'overlapping disks')
    return sum(radius2)


def radius_ceiling(a,b,perm,scale):
    n = len(a)
    require(len(b)==n and all(type(i) is int for i in perm) and sorted(perm)==list(range(n)),'invalid permutation')
    def edge(i,j):
        # Each permitted endpoint norm supplies the convexity-based interval ceiling.
        result = 0
        for coords in [a,b]:
            q = sum((x-y)**2 for x,y in zip(coords[i],coords[j]))
            d = isqrt(q)
            result = max(result,d+int(d*d!=q))
        return result
    value = 0
    for i,j in enumerate(perm):
        if i!=j:
            value += edge(i,j)
        else:
            x,y = a[i]; xx,yy=b[i]
            cap = min(max(x,xx),max(y,yy),scale-min(x,xx),scale-min(y,yy))
            value += 2*min([cap]+[edge(i,k) for k in range(n) if k!=i])
    return value


def chord_endpoints(a,b,perm,cap_codes,scale):
    require(all(type(i) is int for i in perm) and sorted(perm)==list(range(len(a))) and len(cap_codes)==len(a),'invalid chord shape')
    values = []
    for coords in (a,b):
        total = 0
        for i,(j,code) in enumerate(zip(perm,cap_codes)):
            require(type(code) is int,'invalid cap code')
            if i!=j:
                require(code==-1,'cap code on an off-diagonal entry')
                nearest = j
            elif 0<=code<4:
                x,y = coords[i]
                total += 2*[x,y,scale-x,scale-y][code]
                continue
            else:
                nearest = code-4
                require(0<=nearest<len(a) and nearest!=i,'invalid neighbor cap')
            q = sum((p-r)**2 for p,r in zip(coords[i],coords[nearest]))
            d = isqrt(q)
            total += (2 if i==j else 1)*(d+int(d*d!=q))
        values.append(total)
    return values


def chord_ceiling(a,b,perm,cap_codes,scale):
    return max(chord_endpoints(a,b,perm,cap_codes,scale))


def envelope_peak(lines):
    """Return a maximizer and value of the lower envelope on [0,1]."""
    require(bool(lines),'empty chord collection')
    points = {Fraction(0),Fraction(1)}
    for (a,b),(c,d) in combinations(lines,2):
        slope = (b-a)-(d-c)
        if slope:
            crossing = Fraction(c-a,slope)
            if 0<crossing<1:
                points.add(crossing)
    high,t = max((min(a+t*(b-a) for a,b in lines),t) for t in points)
    return t,high


def affine_ceiling(lines):
    """Ceil the maximum of the minimum of a finite set of affine functions."""
    _,high = envelope_peak(lines)
    return -(-high.numerator//high.denominator)


def at(left,right,index,depth):
    require(type(depth) is int and 0<=depth<=20 and type(index) is int and 0<=index<=1<<depth,'invalid dyadic coordinate')
    d = 1<<depth
    rows = []
    for a,b in zip(left,right):
        row = [(x*(d-index)+y*index) for x,y in zip(a,b)]
        require(not any(v%d for v in row),'fraction off grid')
        rows.append([v//d for v in row])
    return rows


def verify_case(origin, targets, proof, scale):
    require(type(scale) is int and scale>0 and targets,'invalid scale or domain')
    read_centers(origin,scale)
    for target in targets:
        read_centers(target,scale)
        require(len(target)==len(origin),'unmatched path endpoints')
    seg,ix,depth,radii = proof['witness']
    require(type(seg) is int and 0<=seg<len(targets),'witness segment mismatch')
    lo = verify_point(at(origin,targets[seg],ix,depth),radii,scale)
    hi = lo
    coverage = [[] for _ in targets]
    chord = proof.get('rule','box')
    require(chord in ('box','chord','line_bank'),'unknown certificate rule')
    for leaf in proof['leaves']:
        if chord=='chord':
            seg,depth,i,upper,perm,codes = leaf
        elif chord=='box':
            seg,depth,i,upper,perm = leaf
        else:
            seg,depth,i,upper,bank = leaf
        require(type(seg) is int and 0<=seg<len(targets),'unknown segment')
        a = at(origin,targets[seg],i,depth); b = at(origin,targets[seg],i+1,depth)
        if chord=='line_bank':
            require(1<=len(bank)<=6,'invalid chord collection size')
            exact = affine_ceiling([chord_endpoints(a,b,p,c,scale) for p,c in bank])
        elif chord=='chord':
            exact = chord_ceiling(a,b,perm,codes,scale)
        else:
            exact = radius_ceiling(a,b,perm,scale)
        require(upper==exact,'incorrect ceiling')
        coverage[seg].append((Fraction(i,1<<depth),Fraction(i+1,1<<depth)))
        hi = max(hi,exact)
    for segments in coverage:
        edge = Fraction(0)
        for a,b in sorted(segments):
            require(a==edge,'missing or duplicated leaf')
            edge = b
        require(edge==1,'incomplete path')
    require(lo==proof['lo2'] and hi==proof['hi2'],'reported bracket differs')
    return lo,hi
