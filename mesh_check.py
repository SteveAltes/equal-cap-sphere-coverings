#!/usr/bin/env python3
"""Second proof by closed oriented cone meshes for the new designs.

No imports from the first verifier. No file of faces is read. No reliance on
the correctness of Qhull: the mesh is checked by integer signs, directed edge
cancellation, and rigorous Arb bounds on the angles. The symmetry group is
rebuilt from unit quaternions, not the first checker's matrix generators.
Research direction: Steve Altes and Remy Altes. Work: Perplexity Computer.
"""
import argparse
import json
from itertools import permutations, combinations, product
from math import isqrt
from pathlib import Path
from flint import arb, ctx
import numpy as np
from scipy.spatial import ConvexHull

ctx.prec = 256
HERE = Path(__file__).resolve().parent
L = 10**24
S = 10**61
ROOT = isqrt(5*S*S)+1


def check(test,why):
    if not test:
        raise ValueError(why)


def plus(x,y):
    return x[0]+y[0],x[1]+y[1]


def minus(x,y):
    return x[0]-y[0],x[1]-y[1]


def times(x,y):
    return x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def scale(f,x):
    return f*x[0],f*x[1]


def gtzero(a,b):
    if a==0:
        return b>0
    if (a>0)==(b>=0):
        return a>0
    return (a>0)==(a*a>5*b*b)


def quaternions():
    # Quaternion components (w,x,y,z), all multiplied by 4.
    zero = (0,0)
    for j in range(4):
        yield [zero]*j+[(4,0)]+[zero]*(3-j)
    for signs in product((-2,2),repeat=4):
        yield [(s,0) for s in signs]
    for perm in permutations(range(4)):
        if sum(x>y for x,y in combinations(perm,2))%2==0:
            continue
        for a,b,c in product((-1,1),repeat=3):
            v = zero,(2*a,0),(b,b),(-c,c)
            yield [v[j] for j in perm]


def rotations():
    out = set()
    for w,x,y,z in quaternions():
        check(plus(plus(times(w,w),times(x,x)),plus(times(y,y),times(z,z)))==(16,0),
              'not a unit quaternion')
        v = x,y,z
        entries = []
        for i in range(3):
            for j in range(3):
                if i==j:
                    a = minus((16,0),scale(2,plus(times(v[(i+1)%3],v[(i+1)%3]),
                                                   times(v[(i+2)%3],v[(i+2)%3]))))
                else:
                    a = scale(2,plus(times(v[i],v[j]),scale(1 if (i-j)%3==1 else -1,
                                                            times(w,v[3-i-j]))))
                check(a[0]%4==a[1]%4==0,'rotation units')
                entries.append((a[0]//4,a[1]//4))
        out.add(tuple(entries))
    check(len(out)==60,'wrong number of rotations')
    return sorted(out)


QROT = rotations()


def rotrays(s):
    # Unscaled x,y,z in Q(sqrt(5)). A factor of four is immaterial.
    if s==12:
        u,v,w = (2,0),(1,1),(0,0)
    elif s==20:
        u=v=w=(1,0)
    elif s==30:
        u,v,w=(1,0),(0,0),(0,0)
    else:
        u,v,w=[(z,0) for z in s]
    allrays = set()
    for g in QROT:
        allrays.add(tuple(plus(plus(times(g[j],u),times(g[j+1],v)),times(g[j+2],w))
                          for j in (0,3,6)))
    check(len(allrays)==(s if type(s) is int else 60),'orbit mismatch')
    return sorted(allrays)


def approx(raw):
    # The following first two lines just guess P. The sign tests then
    # directly certify ||P - L raw/||raw|| || < 3 over Q(sqrt(5)).
    x,y,z = [a*S+b*ROOT for a,b in raw]
    m = isqrt(x*x+y*y+z*z)
    p,q,r = ((L*v+m//2)//m for v in (x,y,z))
    u,v,w = raw
    norm2 = plus(plus(times(u,u),times(v,v)),times(w,w))
    dp = plus(plus(scale(p,u),scale(q,v)),scale(r,w))
    d = p*p+q*q+r*r+L*L-9
    check(gtzero(*dp) and gtzero(*minus(scale(4*L*L,times(dp,dp)),scale(d*d,norm2))),
          'point approximation failed')
    return p,q,r


def load(n):
    if n<1000:
        path = HERE/'cases'/str(n)
        ps = [approx(tuple((int(x),0) for x in line.split()[:3])) for line in
              (path/'centers.txt').read_text().splitlines()]
        k = json.loads((path/'bounds.json').read_text())['new_upper_ndeg']
    else:
        data = json.loads((HERE/'rotations'/f'{n}.json').read_text())
        ps = [approx(v) for s in data['seeds'] for v in rotrays(s)]
        k = data['upper_ndeg']
    check(len(ps)==n,'count')
    return ps,k


def mesh(points,faces,upper):
    # A ray in a positively oriented triangle is a positive combination
    # of its vertices. The reversed edge test leaves no boundary on S^2
    # outside the finite vertex set. See manuscript.md for the proof.
    pending = {}
    num,den = 10*L*L,1
    direction = None
    for i,j,k in faces:
        a,b,c = points[i],points[j],points[k]
        x,y,z = b[0]-a[0],b[1]-a[1],b[2]-a[2]
        r,s,t = c[0]-a[0],c[1]-a[1],c[2]-a[2]
        p,q,u = y*t-z*s,z*r-x*t,x*s-y*r
        h = a[0]*p+a[1]*q+a[2]*u
        check(h!=0,'degenerate cone')
        if h<0:
            j,k = k,j
            p,q,u,h = -p,-q,-u,-h
        h2,g = h*h,p*p+q*q+u*u
        if h2*den<num*g:
            num,den,direction=h2,g,(p,q,u)
        for lo,hi in ((i,j),(j,k),(k,i)):
            key,sig = ((lo,hi),1) if lo<hi else ((hi,lo),-1)
            balance = pending.get(key,0)+sig
            if balance:
                pending[key]=balance
            else:
                del pending[key]
    check(direction is not None and not pending,'unpaired directed edge')
    def cutoff(j):
        return (arb.pi()*j/180000000000).cos()*L
    check((arb(num)/den).sqrt()-3>cutoff(upper),'upper angle not certified')
    # For the lower endpoint this one ray must miss every smaller cap.
    p,q,r = direction
    mx = max(p*x+q*y+r*z for x,y,z in points)
    check(arb(mx)/arb(p*p+q*q+r*r).sqrt()+3<cutoff(upper-1),
          'lower angle not certified')
    return len(faces)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('counts',nargs='*',type=int)
    ns = ap.parse_args().counts
    if not ns:
        ns = sorted([int(p.name) for p in (HERE/'cases').iterdir() if p.name.isdigit()]
                    +[int(p.stem) for p in (HERE/'rotations').glob('*.json')])
    check(ns,'empty input')
    count=0
    for n in ns:
        ps,k = load(n)
        guess = ConvexHull(np.array(ps,dtype=float)/float(L)).simplices.tolist()
        count += mesh(ps,guess,k)
        print(f'PASS {n}: mesh, both endpoints, {len(guess)} cones',flush=True)
    print(f'PASS {len(ns)} cases with {sum(ns)} directions and {count} cones.')


if __name__=='__main__':
    main()
