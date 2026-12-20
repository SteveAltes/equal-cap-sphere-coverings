#!/usr/bin/env python3
"""Replay the successful triangulations and build new, separately certified files.

Research direction: Steve Altes and Remy Altes.
Research, mathematics, search, verification and writing: Perplexity Computer.
The proof needs only verify.py and cases/, not this floating-point search.
"""
import argparse
import ctypes as ct
import json
import math
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial import ConvexHull

import verify as V

HERE = Path(__file__).resolve().parent
SCHEDULE = [
    (.05, 55, .001), (.015, 78, .00035), (.004, 135, .0001),
    (.0015, 190, 4e-5), (.0005, 260, 1e-5), (.00015, 410, 2e-6),
    (.00006, 490, 1e-6), (.00002, 600, 5e-7), (6e-6, 760, 2e-7),
    (1e-6, 900, 8e-8)
]


def build(tmp):
    out = Path(tmp) / 'relax.so'
    subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared',
                    str(HERE/'relax.cpp'),'-o',str(out)],check=True)
    lib = ct.CDLL(str(out))
    p, i = ct.c_void_p, ct.c_int
    lib.relax.argtypes = [i,p,i,p,i,p,p,p,p,p]
    lib.repel.argtypes = [i,p,i,i,ct.c_double]
    return lib


def unit(x):
    return x/np.linalg.norm(x,axis=1,keepdims=True)


def replicate_seed(lib,n,recipe):
    # Consume the discovery run's draws, including unused perturbed starts.
    rng = np.random.default_rng(recipe['rng'])
    for _ in range(recipe['trial']+1):
        u = rng.uniform()
        power = int(rng.choice([1,1,2,4]))
        p = rng.normal(size=(n,3))
        if u>=.54:
            rng.uniform(.25,1.45)
        it = int(rng.choice([35,55,90,140]))
    V.require(u<.54 and power==recipe['power'] and it==recipe['iterations'],
              'unexpected seed draws')
    x = unit(p)
    lib.repel(n,x.ctypes.data,power,it,.05)
    return x


def orient(x,f):
    f = np.asarray(f,dtype=np.int32,order='C').copy()
    a,b,c = x[f].transpose(1,0,2)
    mask = (np.cross(b-a,c-a)*a).sum(1) < 0
    f[mask] = f[mask,::-1]
    return f


def sorted_faces(f):
    return sorted(tuple(sorted(map(int,t))) for t in f)


def flip(f,u,v):
    """Replace diagonal uv of two incident triangles by the opposite diagonal."""
    tt = sorted_faces(f)
    around = [t for t in tt if u in t and v in t]
    V.require(len(around) == 2,'not an edge with two faces')
    a,b = [next(i for i in t if i not in (u,v)) for t in around]
    V.require(a != b and not any(a in t and b in t for t in tt),
              'opposite diagonal already present')
    return sorted_faces([t for t in tt if t not in around]+[(a,b,u),(a,b,v)])


def smooth(p,f,iterations):
    s = f.ravel()
    t = f[:,[1,2,0]].ravel()
    d = np.bincount(s)
    for _ in range(iterations):
        center = np.stack([np.bincount(s,weights=q) for q in p[t].T],axis=1)
        center /= d[:,None]
        p = unit(.4*p+.6*(center-center.mean(0)))
    return p


def optimize(lib,x,f,schedule=SCHEDULE):
    p = np.array(x,dtype='d',order='C')
    f = np.ascontiguousarray(f,dtype='i')
    w = np.ones(len(f))
    epsilon = np.array([r[0] for r in schedule],dtype='d')
    iterations = np.array([r[1] for r in schedule],dtype='i')
    tol = np.array([r[2] for r in schedule],dtype='d')
    values = np.empty(len(epsilon))
    calls = lib.relax(len(p),p.ctypes.data,len(f),f.ctypes.data,len(epsilon),
                      epsilon.ctypes.data,iterations.ctypes.data,tol.ctypes.data,
                      values.ctypes.data,w.ctypes.data)
    return p,w,values,calls


def equalize(p,f,w):
    # Linearized least-norm correction to equalize the active support values.
    # Keep a correction only if it preserves or improves the worst support.
    g = f[w>1e-5]
    def heights(x):
        a,b,c = x[f].transpose(1,0,2)
        return (unit(np.cross(b-a,c-a))*a).sum(1)
    for _ in range(3):
        a,b,c = p[g].transpose(1,0,2)
        area = np.cross(b-a,c-a)
        normal = unit(area)
        support = (normal*a).sum(1)
        J = np.zeros((len(g),len(p)*3+1))
        for j,(x,y,z) in enumerate(((a,b,c),(b,c,a),(c,a,b))):
            bary = (np.cross(y,z)*area).sum(1)/(area*area).sum(1)
            grad = bary[:,None]*(normal-(normal*x).sum(1)[:,None]*x)
            J[np.arange(len(g))[:,None],3*g[:,j,None]+np.arange(3)] = grad
        J[:,-1] = -1
        v = np.linalg.lstsq(J,support.mean()-support,rcond=1e-11)[0][:-1]
        z = unit(p+v.reshape(-1,3))
        if heights(z).min() < heights(p).min()-5e-16:
            break
        p = z
    return p


def rational(p):
    # Invert a stereographic chart on the hemisphere containing p.
    Q = 10**15
    a,b = [round(Q*float(z)/(1+abs(float(p[2])))) for z in p[:2]]
    s = 1 if p[2]>=0 else -1
    x,y,z,w = 2*a*Q,2*b*Q,s*(Q*Q-a*a-b*b),Q*Q+a*a+b*b
    d = math.gcd(x,y,z,w)
    return (x//d,y//d,z//d,w//d)


def lines(path,rows):
    path.write_text(''.join(' '.join(map(str,t))+'\n' for t in rows))


def info(x):
    h = ConvexHull(unit(x))
    k = np.argmax(h.equations[:,3])
    radius = np.degrees(np.arccos(-h.equations[k,3]))
    ray = [round(float(a)*10**15) for a in h.equations[k,:3]]
    return math.ceil(radius*V.SCALE), ray


def construct(lib,folder,recipe,reference_hash,tab,redraw=False):
    raw = (folder/'reference.csv').read_bytes()
    V.require(V.sha256(raw).hexdigest()==reference_hash,'reference file changed')
    old = np.loadtxt(folder/'reference.csv',delimiter=',')
    lines(folder/'reference_faces.txt',sorted_faces(ConvexHull(old).simplices))
    if recipe['seed']=='HSS':
        p = unit(old)
    elif recipe['seed']=='Thomson':
        p = unit(np.loadtxt(folder/'seed.xyz',skiprows=2,usecols=(1,2,3)))
    else:
        V.require(recipe['seed']=='repulsion','bad seed type')
        p = unit(np.loadtxt(folder/'start.txt'))
        if redraw:
            p = unit(replicate_seed(lib,len(p),recipe))
    faces = sorted_faces(ConvexHull(p).simplices)
    for a,b in recipe['flips']:
        faces = flip(faces,a,b)
    f = orient(p,faces)
    z = smooth(p,f,7+2*len(recipe['flips']))
    f = orient(z,faces)
    z,w,_,_ = optimize(lib,z,f)
    z = equalize(z,f,w)
    V.require(sorted_faces(ConvexHull(z).simplices)==faces,'topology changed')
    coords = [rational(p) for p in z]
    lines(folder/'centers.txt',coords)
    lines(folder/'faces.txt',faces)
    s1,_ = V.hull_test(coords,faces,True)
    a0,hole = info(old)
    a1,_ = info(np.array([[x/v,y/v,z/v] for x,y,z,v in coords]))
    meta = dict(reference_sha256=reference_hash,table_ndeg=tab,old_upper_ndeg=a0,
                new_upper_ndeg=a1,old_hole_ray=hole,inradius_squared=str(s1))
    (folder/'bounds.json').write_text(json.dumps(meta,indent=2)+'\n')
    V.check_case(folder)
    print(f'{folder.name}: verified < {V.angle_string(a1)} degrees',flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('counts',type=int,nargs='*')
    ap.add_argument('--output',type=Path,default=HERE/'replayed')
    ap.add_argument('--redraw',action='store_true',
                    help='retry the selected repulsion starts instead of their checkpoints')
    args = ap.parse_args()
    r = json.loads((HERE/'recipes.json').read_text())
    with TemporaryDirectory() as tmp:
        lib = build(tmp)
        for n in (args.counts or sorted(map(int,r))):
            original = HERE/'cases'/str(n)
            folder = args.output/str(n)
            folder.mkdir(parents=True,exist_ok=True)
            meta = json.loads((original/'bounds.json').read_text())
            for seed in ('reference.csv','seed.xyz','start.txt'):
                if (original/seed).exists():
                    shutil.copyfile(original/seed,folder/seed)
            construct(lib,folder,r[str(n)],meta['reference_sha256'],meta['table_ndeg'],
                      args.redraw)


if __name__=='__main__':
    main()
