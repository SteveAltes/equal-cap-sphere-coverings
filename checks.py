#!/usr/bin/env python3
"""Deterministic sanity checks and attempted falsifications of the checker."""
from fractions import Fraction as F
from itertools import product
from random import Random
import json
import verify as V

ROOT = V.HERE/'cases'


def reject(name, op, *args):
    try:
        op(*args)
    except ValueError as e:
        print('PASS rejected',name,':',e)
        return
    raise RuntimeError('accepted a bad control: '+name)


def main():
    # Six face centers of the unit cube give the regular octahedron.
    octa = [(1,0,0,1),(-1,0,0,1),(0,1,0,1),(0,-1,0,1),
            (0,0,1,1),(0,0,-1,1)]
    faces = list(product((0,1),(2,3),(4,5)))
    V.require(V.hull_test(octa,faces,True)==(F(1,3),F(0)), 'octahedron')
    V.require(V.PILO > F('3.1415926535897932') and
              V.PIHI < F('3.1415926535897933'),'pi sanity check')
    lo,hi = V.cos_bracket(30*V.SCALE)
    V.require(lo**2 < F(3,4) < hi**2,'30-degree cosine control')
    print('PASS octahedron, pi and 30-degree cosine controls')
    reject('one missing face',V.hull_test,octa,faces[:-1],True)
    reject('duplicate face',V.hull_test,octa,faces[:-1]+[faces[0]],True)
    reject('zero denominator',V.hull_test,[(1,0,0,0)]+octa[1:],faces,True)
    reject('parallel duplicate',V.hull_test,[octa[1]]+octa[1:],faces,True)
    reject('plane through origin',V.hull_test,octa,[(0,1,2)]+faces[1:],True)
    reject('all in one closed hemisphere',V.hull_test,octa[:5]+[(3,4,0,5)],faces,True)
    reject('non-unit point',V.hull_test,[(10**15,1,0,10**15)]+octa[1:],faces,True)
    reject('supporting plane failure',V.hull_test,octa[:5]+[(3,4,12,13)],faces,True)
    reject('negative radius',V.cos_bracket,-1)
    reject('zero radius',V.cos_bracket,0)
    reject('unsupported large angle',V.cos_bracket,90*V.SCALE)
    reject('non-integer endpoint',V.cos_bracket,F(1,2))
    reject('zero hole ray',V.hole_test,octa,[0,0,0],1)
    rng = Random(7771)
    for n in sorted(int(f.name) for f in ROOT.iterdir() if f.name.isdigit()):
        folder = ROOT/str(n)
        _,a0,a1,q = V.check_case(folder)
        meta = json.loads((folder/'bounds.json').read_text())
        def rows(name):
            return [tuple(map(int,s.split())) for s in
                    (folder/name).read_text().splitlines()]
        p = rows('centers.txt')
        g = rows('faces.txt')
        # Reorder points, reflect a coordinate, interchange axes, multiply each
        # homogeneous tuple by a huge independent integer, and reverse faces.
        ids = list(range(n))
        rng.shuffle(ids)
        t = [None]*n
        for j,(x,y,z,w) in enumerate(p):
            scale = rng.randrange(1,10**38)
            t[ids[j]] = tuple(v*scale for v in (-z,x,y,w))
        faces = [[ids[i] for i in reversed(f)] for f in reversed(g)]
        V.require(V.hull_test(t,faces,True)==(q,F(0)), 'invariance failure')
        # Shift a certified bound inward by one nanodegree. It must fail.
        reject(f'{n} overly strong upper bound',V.enclose,q,F(0),a1-1)
        reject(f'{n} false lower bound',V.enclose,q,F(0),a1+1)
        reject(f'{n} old hole on the new layout',V.hole_test,p,
               meta['old_hole_ray'],a0-1)
        print('PASS invariance at',n)
    for n,half,uncertainty in [(100,F('12.935'),F(5)),(115,F('12.05'),F('.15'))]:
        _,a0,a1,_ = V.check_case(ROOT/str(n))
        V.require(F(a0-1,V.SCALE) > half > F(a1,V.SCALE)+uncertainty/3600,
                  'pointing-error example')
        print('PASS angular margin at',n)


if __name__=='__main__':
    main()
