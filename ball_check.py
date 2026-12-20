#!/usr/bin/env python3
"""Optional independent 256-bit ball evaluation of angles, including the old files."""
from pathlib import Path
import json
from flint import arb as A, ctx

ctx.prec = 256
root = Path(__file__).resolve().parent/'cases'


def unit(p):
    length = sum(x*x for x in p).sqrt()
    return tuple(x/length for x in p)


def evaluate(p, path):
    # Solve p_i . x = 1 on each certified triangle using Arb determinants.
    # Here all inputs, old included, have already been normalized in Arb.
    # Then radius = acos(1 / ||x||) at the furthest vertex.
    intervals = []
    for line in path.read_text().splitlines():
        i,j,k = map(int,line.split())
        (a,b,c),(d,e,f),(g,h,l) = p[i],p[j],p[k]
        den = a*(e*l-f*h)-b*(d*l-f*g)+c*(d*h-e*g)
        x = ((e*l-f*h)-b*(l-f)+c*(h-e))/den
        y = (a*(l-f)-(d*l-f*g)+c*(d-g))/den
        z = (a*(e-h)-b*(d-g)+(d*h-e*g))/den
        intervals.append((1/(x*x+y*y+z*z).sqrt()).acos()*180/A.pi())
    return intervals


def main():
    for n in sorted(int(f.name) for f in root.iterdir() if f.name.isdigit()):
        folder = root/str(n)
        meta = json.loads((folder/'bounds.json').read_text())
        new = [unit([A(x) for x in line.split()[:3]]) for line in
               (folder/'centers.txt').read_text().splitlines()]
        old = [unit([A(x) for x in line.split(',')]) for line in
               (folder/'reference.csv').read_text().splitlines()]
        for data,faces,key in [(old,'reference_faces.txt','old_upper_ndeg'),
                               (new,'faces.txt','new_upper_ndeg')]:
            vals = evaluate(data,folder/faces)
            k = meta[key]
            if (len(vals)!=2*n-4 or not all(r<A(k)/10**9 for r in vals)
                or not any(r>A(k-1)/10**9 for r in vals)):
                raise ValueError(f'bad interval at {n}: {key}')
        print(f'PASS {n}  both angle intervals reproduced with 256-bit Arb')


if __name__=='__main__':
    main()
