#!/usr/bin/env python3
"""Generate icosahedral designs. The nonsymbolic search is not a proof.

Research direction: Steve Altes and Remy Altes.
Mathematics, algorithms, computations, writing and self-review: Perplexity Computer.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import math

import numpy as np
from scipy.spatial import ConvexHull, cKDTree

import construct as C
import icosa as I
import verify as V

FAST = [(.11,113,.001),(.027,165,.0002),(.007,169,.00004),
        (.0015,240,.00002),(.0003,298,.000015)]
LONG = [(.17,148,.0005),(.05,230,.0001),(.02,232,.00005),
        (.009,288,.00001),(.004,365,.000005),(.0015,430,.000004),
        (.0006,625,1e-6),(.0002,760,1e-6),(.00005,900,1e-7),
        (.00001,1600,5e-8)]
ROT = ((np.array(I.GROUP) @ np.array([1.,np.sqrt(5)]))/4).reshape(-1,3,3)


def hull(p):
    return C.orient(p,ConvexHull(p).simplices)


def lattice(i,j):
    # Barycentric coordinates of triangular-lattice sites in a net face.
    phi = (1+np.sqrt(5))/2
    v = C.unit(np.array([np.roll([0,x,y*phi],k) for x in (1,-1)
                         for y in (1,-1) for k in (0,1,2)]))
    T = i*i+i*j+j*j
    cells = []
    for x in range(-j,i+1):
        for y in range(i+j+1):
            b = (i+j)*x+j*y
            c = i*y-j*x
            a = T-b-c
            if min(a,b,c)>=0:
                cells.append([a,b,c])
    p = C.unit((np.array(cells)@v[hull(v)]).reshape(-1,3))
    idx = np.unique(p.round(10),axis=0,return_index=True)[1]
    V.require(len(idx)==10*T+2,'initial grid')
    return p[idx]


def strips(p,k,turn):
    # Around every vertex of degree 5 remove k vertices on each emanating
    # straight path and triangulate the two banks with consistent diagonals.
    f = hull(p)
    nxt = [{} for _ in p]
    for a,b,c in f.tolist():
        nxt[a][b]=c
        nxt[b][c]=a
        nxt[c][a]=b
    change = []
    remove = set()
    for a,star in enumerate(nxt):
        if len(star)!=5:
            continue
        for v in star:
            x,y = a,v
            for t in range(1,k+1):
                V.require(len(nxt[y])==6,'non-hexagonal path')
                z = nxt[y][nxt[y][nxt[y][x]]]
                left,right = nxt[y][z],nxt[z][y]
                remove.add(y)
                if t==1:
                    change.append([a,left,right])
                elif turn==1:
                    change.extend([[ll,rr,right],[ll,left,right]])
                else:
                    change.extend([[ll,rr,left],[rr,left,right]])
                x,y = y,z
                ll,rr = left,right
            change.append([z,left,right])
    V.require(len(remove)==60*k,'paths overlap')
    keep = np.ones(len(p),dtype=bool)
    keep[list(remove)] = False
    h = np.vstack([f[keep[f].all(1)],change])
    V.require(keep[h].all() and len(h)==2*sum(keep)-4,'bad retriangulation')
    q = p[keep].copy()
    return q,C.orient(q,(np.cumsum(keep)-1)[h])


def generate(lib,params):
    i,j,k,turn,mode = params
    p,f = strips(lattice(i,j),k,turn)
    z = C.smooth(p,f,20)
    return C.optimize(lib,z,f,FAST if mode=='fast' else LONG)[0]


def symmetrize(x):
    # Identify approximate orbits, then average in the frame of one vertex.
    # Closeness is just a search diagnostic. The checker reconstructs the
    # final set solely from exact seeds, not from x or these assignments.
    tree = cKDTree(x)
    seen = np.zeros(len(x),dtype=bool)
    seeds = []
    for i,p in enumerate(x):
        if seen[i]:
            continue
        dist,ids = tree.query(ROT@p)
        count = len(set(ids))
        V.require(max(dist)<1.2/np.sqrt(len(x)) and not seen[ids].any(),
                  'cannot identify approximate orbit')
        seen[ids] = True
        if count in I.AXES:
            seeds.append(count)
        else:
            V.require(count==60,'invalid orbit')
            v = np.einsum('kji,kj->i',ROT,x[ids])
            seeds.append([round(10**16*float(q)) for q in v/np.linalg.norm(v)])
    return seeds


def propose(x,params,benchmark):
    seeds = symmetrize(x)
    n = len(x)
    points,actions = I.rays(seeds,n)
    p = np.array(points,dtype=float)/float(I.W)
    h = ConvexHull(p)
    known = set()
    reps = []
    for v in h.simplices.tolist():
        t = tuple(sorted(v))
        if t not in known:
            reps.append(t)
            known.update(I.images(t,actions))
    V.require(len(known)==2*n-4,'numerical hull is not symmetric')
    angle = np.degrees(np.arccos(min(-h.equations[:,3])))
    k = math.ceil(angle*V.SCALE)
    data = dict(n=n,construction=params,upper_ndeg=k,table_ndeg=benchmark,
                seeds=seeds,face_orbits=sorted(reps))
    # In rare cases double precision at a nanodegree boundary is inadequate.
    # Pick an integer endpoint by exact support comparisons instead.
    lo,hi,_ = I.hull_bounds(points,actions,reps)
    for r in (k,k+1,k-1):
        if V.cos_bracket(r)[1]<lo and hi<V.cos_bracket(r-1)[0]:
            data['upper_ndeg']=r
            return data
    raise ArithmeticError('could not resolve nanodegree')


def write(data,folder):
    folder.mkdir(exist_ok=True,parents=True)
    n = data['n']
    I.certify(data)
    (folder/f'{n}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('PASS',n,V.angle_string(data['upper_ndeg']),data['construction'],flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('counts',nargs='*',type=int)
    ap.add_argument('--output',type=Path,default=I.HERE/'replayed_rotations')
    args = ap.parse_args()
    V.require(args.output.resolve()!=I.ROOT.resolve(),'choose a different output')
    sizes = args.counts or sorted(int(p.stem) for p in I.ROOT.glob('*.json'))
    with TemporaryDirectory() as temp:
        lib = C.build(temp)
        for n in sizes:
            old = json.loads((I.ROOT/f'{n}.json').read_text())
            recipe = old['construction']
            q = generate(lib,recipe)
            V.require(len(q)==n,'point count')
            write(propose(q,recipe,old['table_ndeg']),args.output)


if __name__=='__main__':
    main()
