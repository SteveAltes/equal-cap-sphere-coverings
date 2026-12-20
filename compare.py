#!/usr/bin/env python3
"""A strict lower bound for each previous icosahedral layout, not a table lookup.

Research direction: Steve Altes and Remy Altes.
Mathematics, algorithms, computations, writing and initial review: Perplexity Computer.
"""
import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import icosa as I
import verify as V

HERE = V.HERE
OLD = HERE/'previous'
ARCHIVE = '2701af7f7de98ae691d2e5ded73a8b8852186670634b1e211481bb2d736a9d66'
SPECIAL = {
    '0.5257311121191336,0.8506508083520399,0.0000000000000000':12,
    '0.5773502691896258,0.5773502691896258,0.5773502691896258':20,
    '1.0000000000000000,0.0000000000000000,0.0000000000000000':30
}


def table():
    rows = {}
    with (HERE/'icosahedral_table.csv').open(newline='') as f:
        for r in csv.DictReader(f):
            n,i,j = (int(r[key]) for key in ('n','i','j'))
            k = F(r['published_degrees'])*V.SCALE
            V.require(k.denominator==1 and k%100==0,'printed precision')
            V.require(n==2+10*(i*i+i*j+j*j),'published grid size')
            name = f'icov3-{n}-{i}-{j}.txt'
            V.require(name not in rows.setdefault(n,{}),'duplicate entry')
            rows[n][name] = int(k)
    V.require(len(rows)==234 and sum(map(len,rows.values()))==267,'index size')
    return rows


def raw_seed(line):
    a,b,c,_ = V.homogeneous(line)
    return ((a,0),(b,0),(c,0))


def positive(a,b):
    """Sign of a+b*sqrt(5), without evaluating a square root."""
    if b>0:
        return a>=0 or a*a<5*b*b
    if b<0:
        return a>0 and a*a>5*b*b
    return a>0


def outside(seed,ray,D2,L):
    # y = 4g seed. For positive y.ray prove (y.ray)^2 D^2 <
    # C^2 ||ray||^2 ||y||^2 where C/D is below cos(target).
    na,nb = I.inner(seed,seed)
    V.require(positive(na,nb),'zero direction')
    pa,pb = 16*L*na,16*L*nb
    rays = set()
    for g in I.GROUP:
        y = I.apply(g,seed)
        rays.add(y)
        u,v,w = y
        a = u[0]*ray[0]+v[0]*ray[1]+w[0]*ray[2]
        b = u[1]*ray[0]+v[1]*ray[1]+w[1]*ray[2]
        if positive(a,b):
            V.require(positive(pa-D2*(a*a+5*b*b),pb-2*D2*a*b),
                      'a reference cap may reach the proposed hole')
    return len(rays)


def hole(raw,n,ray,target):
    V.require(len(ray)==3 and all(type(x) is int for x in ray)
              and V.dot(ray,ray)>0,'bad witness')
    D = 10**24
    C = int(V.cos_bracket(target)[0]*D)
    L = C*C*V.dot(ray,ray)
    count = 0
    for line in raw.decode('ascii').splitlines():
        literal = raw_seed(line)
        if line in SPECIAL:
            expected = SPECIAL[line]
            seed = I.AXES[expected]
            # Test even all 60 images of the printed decimal approximation.
            outside(literal,ray,D**2,L)
        else:
            expected = 60
            seed = literal
        m = outside(seed,ray,D**2,L)
        V.require(m==expected,'old orbit multiplicity')
        count += m
    V.require(count==n,'old orbit total')


def compare(n,design,rows,witnesses):
    V.require(design['n']==n and design['table_ndeg']==min(rows.values()),
              'wrong minimum printed value')
    bottom = []
    for name,k in rows.items():
        record = witnesses[name]
        raw = (OLD/name).read_bytes()
        V.require(sha256(raw).hexdigest()==record['sha256'],'changed coordinates')
        lower = record['lower_ndeg']
        V.require(type(lower) is int and design['upper_ndeg']<lower<k
                  and lower>=k-200,'no strict old/new gap')
        hole(raw,n,record['ray'],lower)
        bottom.append(lower)
    return min(bottom)


def audit_zip(path,witnesses):
    V.require(sha256(path.read_bytes()).hexdigest()==ARCHIVE,'other archive version')
    with ZipFile(path) as z:
        names = {t.split('/')[-1] for t in z.namelist() if '/icov3-' in t}
        V.require(names=={name for rows in table().values() for name in rows},
                  'archive index mismatch')
        for name in witnesses:
            V.require(z.read('SloaneData/'+name)==(OLD/name).read_bytes(),
                      'different rotational reference')
        for p in (HERE/'cases').iterdir():
            if p.name.isdigit():
                V.require(z.read(f'SloaneData/cov3-{p.name}.txt')==
                          (p/'reference.csv').read_bytes(),'different small reference')
    print('PASS byte comparisons to the original MIT ZIP')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('counts',nargs='*',type=int)
    ap.add_argument('--archive',type=Path,help='also audit the external MIT archive')
    args = ap.parse_args()
    rows = table()
    witnesses = json.loads((HERE/'old_holes.json').read_text())
    if args.archive:
        audit_zip(args.archive,witnesses)
    available = {int(p.stem) for p in I.ROOT.glob('*.json')}
    expected = {name for n in available if n in rows for name in rows[n]}
    V.require(set(witnesses)==expected,'unexpected or missing witnesses')
    sizes = args.counts or sorted(available & set(rows))
    total = 0
    for n in sizes:
        design = json.loads((I.ROOT/f'{n}.json').read_text())
        low = compare(n,design,rows[n],witnesses)
        total += len(rows[n])
        print('PASS',n,len(rows[n]),'previous layout(s) >',V.angle_string(low),
              'deg, gain >',V.angle_string(low-design['upper_ndeg']),'deg')
    print(f'PASS explicit missed directions for {total} old layouts at {len(sizes)} sizes.')


if __name__=='__main__':
    main()
