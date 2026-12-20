#!/usr/bin/env python3
"""Exact verification for coverings invariant under icosahedral rotations.

The inputs are unnormalized rays over Q(sqrt(5)).  No floating-point
arithmetic or external package is used by this checker.
Research direction: Steve Altes and Remy Altes.
Mathematics, algorithms, computation, writing and self-review: Perplexity Computer.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import argparse
import collections
import json
import verify as V

require = V.require
HERE = Path(__file__).resolve().parent
ROOT = HERE/'rotations'
W = 10**30
S = 10**80
R = isqrt(5*S*S)
GAP = 24*W + 108
NEIGHBOR = tuple(product((-1,0,1),repeat=3))

# Each integer pair (a,b) represents a+b*sqrt(5). A rotation matrix is
# recorded by the nine entries of FOUR times the rotation, in row order.
E = ((4,0),(0,0),(0,0), (0,0),(4,0),(0,0), (0,0),(0,0),(4,0))
GENERATORS = (
    ((-4,0),(0,0),(0,0), (0,0),(-4,0),(0,0), (0,0),(0,0),(4,0)),
    ((0,0),(4,0),(0,0), (0,0),(0,0),(4,0), (4,0),(0,0),(0,0)),
    ((-1,1),(-1,-1),(2,0), (1,1),(2,0),(-1,1), (-2,0),(-1,1),(1,1))
)
AXES = {12: ((2,0),(1,1),(0,0)), 20: ((1,0),(1,0),(1,0)),
        30: ((1,0),(0,0),(0,0))}


def inner(u,v):
    a=b=0
    for (x,y),(z,t) in zip(u,v):
        a += x*z + 5*y*t
        b += x*t + y*z
    return a,b


def apply(g,p):
    return (inner(g[:3],p),inner(g[3:6],p),inner(g[6:],p))


def mul(g,h):
    out = []
    for i in (0,3,6):
        for j in range(3):
            a,b = inner(g[i:i+3],h[j::3])
            require(a%4==0 and b%4==0,'matrix denominator')
            out.append((a//4,b//4))
    return tuple(out)


def group():
    gs=[E]
    for g in gs:
        for t in GENERATORS:
            h = mul(t,g)
            if h not in gs:
                gs.append(h)
                require(len(gs)<=60,'too many rotations')
    require(len(gs)==60,'not 60 rotations')
    # The three generators preserve orientation: the determinant of 4g is 64.
    for g in GENERATORS:
        def prod3(i,j,k):
            return inner((inner((g[i],),(g[j],)),),(g[k],))
        a,b = [prod3(0,4,8),prod3(1,5,6),prod3(2,3,7)], [
               prod3(2,4,6),prod3(1,3,8),prod3(0,5,7)]
        require(tuple(sum(x)-sum(y) for x,y in zip(zip(*a),zip(*b)))==(64,0),
                'determinant')
    for g in gs:
        require(mul(g,g[::3]+g[1::3]+g[2::3])==E,'nonorthogonal')
    ids = {g:i for i,g in enumerate(gs)}
    mult = [[ids[mul(g,h)] for h in gs] for g in gs]
    ico = {apply(g,AXES[12]) for g in gs}
    base = [(8,0),(4,4),(0,0)]
    expected = set()
    for s,t in product((-1,1),repeat=2):
        v = [(s*base[0][0],0),(4*t,4*t),(0,0)]
        for i in range(3):
            expected.add(tuple(v[i:]+v[:i]))
    require(ico==expected,'wrong icosahedron')
    return tuple(gs),mult


GROUP,MULT = group()


def proxy(v):
    # The true unit direction is v/||v||. Return an integer P such that
    # ||P - W v/||v|| || < 3. See the error analysis in manuscript.md.
    y = tuple(a*S+b*R for a,b in v)
    m = isqrt(V.dot(y,y))
    b = sum(abs(q) for _,q in v)
    require(m > W*(2*b+1),'bad normalization scale')
    return tuple(W*t//m for t in y)


def rays(seeds,n):
    points,actions = [],[]
    for seed in seeds:
        if type(seed) is int:
            require(seed in AXES,'bad axis orbit')
            v,wanted = AXES[seed],seed
        else:
            require(len(seed)==3 and all(type(x) is int for x in seed),'bad ray')
            v,wanted = tuple((x,0) for x in seed),60
        # For a fixed seed these images have equal lengths. Duplicate rays
        # therefore coincide as exact vectors and can be merged before scaling.
        ids = {}
        reps = []
        orbit = []
        for j,g in enumerate(GROUP):
            y = apply(g,v)
            if y not in ids:
                ids[y] = len(points)
                reps.append(j)
                points.append(proxy(y))
            orbit.append(ids[y])
        require(len(ids)==wanted,'incorrect orbit size')
        actions.extend((orbit,j) for j in reps)
    require(len(points)==n,'incorrect number of points')
    # Distinct proxies separated by more than 6 cannot represent the same ray.
    u = sorted(points)
    for i,p in enumerate(u):
        j=i+1
        while j<n and u[j][0]-p[0]<=6:
            q = u[j]
            require(sum((x-y)**2 for x,y in zip(p,q))>36,'indistinct rays')
            j+=1
    return points,actions


def images(tri,actions):
    (a,i),(b,j),(c,k) = [actions[t] for t in tri]
    return {tuple(sorted((a[g[i]],b[g[j]],c[g[k]]))) for g in MULT}


def sub(x,y):
    return (x[0]-y[0],x[1]-y[1],x[2]-y[2])


def nearby(p,bins,length):
    x,y,z = (v//length for v in p)
    for a,b,c in NEIGHBOR:
        yield from bins.get((x+a,y+b,z+c),())


def hull_bounds(points,actions,triangles,all_points=False):
    """Prove strict support and enclose cos(radius) for the exact orbits."""
    n = len(points)
    width = 6*W//isqrt(n)
    bins = collections.defaultdict(list)
    for i,p in enumerate(points):
        bins[tuple(t//width for t in p)].append(i)
    faces = set()
    low = high = F(2)
    for tri in triangles:
        require(len(tri)==3 and all(type(i) is int and 0<=i<n for i in tri)
                and len(set(tri))==3,'bad vertex indices')
        orbit = images(tri,actions)
        require(faces.isdisjoint(orbit),'duplicate face orbit')
        faces.update(orbit)
        a,b,c = (points[u] for u in tri)
        normal = V.cross(sub(b,a),sub(c,a))
        h = V.dot(a,normal)
        if h < 0:
            h,normal = -h,tuple(-x for x in normal)
        square = V.dot(normal,normal)
        l = isqrt(square)
        error = GAP*W + 3*(l+1)
        cut = h - 2*error
        require(l>GAP and cut>0,'degenerate plane')
        # All possibly offending proxies lie within one bin of a in
        # each coordinate. If the sufficient test fails, scan every point.
        if not all_points and 4*((W+3)**2*square-cut**2)<width*width*square:
            candidates = nearby(a,bins,width)
        else:
            candidates = range(n)
        for j in candidates:
            if j not in tri:
                require(V.dot(points[j],normal)<cut,'not strictly supporting')
        low = min(low,F(h-error,W*(l+1+GAP)))
        high = min(high,F(h+error,W*(l-GAP)))
    require(len(faces)==2*n-4,'not all triangles accounted for')
    # A simplicial convex polyhedron has degree(v) incident triangles at v.
    degrees = [0]*n
    for i,j,k in faces:
        degrees[i]+=1
        degrees[j]+=1
        degrees[k]+=1
    require(collections.Counter(degrees)=={5:72,6:n-132,7:60},
            'unexpected defect pattern')
    require(0<low<=high<1,'invalid support interval')
    return low, high, len(faces)


def certify(data,all_points=False):
    n = data['n']
    require(type(n) is int and n>132,'invalid size')
    i,j,k,turn,mode = data['construction']
    require(all(type(z) is int for z in (i,j,k,turn)) and i>=j>=0 and k>0
            and abs(turn)==1 and mode in ('fast','long')
            and n==2+10*(i*i+i*j+j*j-6*k),'invalid construction parameters')
    points,actions = rays(data['seeds'],n)
    lo,hi,count = hull_bounds(points,actions,data['face_orbits'],all_points)
    k = data['upper_ndeg']
    require(type(k) is int,'invalid angle')
    require(V.cos_bracket(k)[1]<lo and hi<V.cos_bracket(k-1)[0],
            'angular enclosure failed')
    table = data['table_ndeg']
    if table is not None:
        require(type(table) is int and table%100==0 and k<table-100,
                'bound not clearly below the printed table')
    return n,k,table,count


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('counts',nargs='*',type=int)
    ap.add_argument('--root',type=Path,default=ROOT)
    ap.add_argument('--all-points',action='store_true',
                    help='skip spatial pruning and test each face representative against every point')
    args = ap.parse_args()
    sizes = args.counts or sorted(int(p.stem) for p in args.root.glob('*.json'))
    require(sizes and len(set(sizes))==len(sizes),'empty or duplicate size list')
    matched=total=triangles=size=series=0
    for num in sizes:
        data = json.loads((args.root/f'{num}.json').read_text())
        n,k,benchmark,m = certify(data,args.all_points)
        require(num==n,'misnamed certificate')
        matched += benchmark is not None
        total += m
        size += n
        triangles += len(data['face_orbits'])
        series += n in {30*i*i+2 for i in range(16,52)}
        print(f'PASS {n:5d}  radius < {V.angle_string(k)} deg, '
              f'{len(data["face_orbits"])} orbits / {m} facets')
    print(f'PASS {len(sizes)} icosahedral cases: {matched} printed comparisons, '
          f'{len(sizes)-matched} additional designs; {series} of 36 diagonal sizes.')
    print(f'{size} points, {triangles} face representatives, {total} full facets.')


if __name__=='__main__':
    main()
