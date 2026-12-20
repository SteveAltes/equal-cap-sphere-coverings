#!/usr/bin/env python3
"""Exact, offline standard-library checker for equal-cap spherical coverings.

Research direction: Steve Altes and Remy Altes.
Mathematical work, implementation and initial checks: Perplexity Computer.

No optimizer, floating-point operation, numerical library, or network access is
used here.  The proof of the finite tests is in manuscript.md.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
import argparse
import json

HERE = Path(__file__).resolve().parent
SCALE = 10**9  # endpoints, in billionths of a degree


def require(test, message):
    if not test:
        raise ValueError(message)


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def delta(u, v):
    # numerator of v - u, with a positive denominator
    return tuple(u[3]*v[i] - v[3]*u[i] for i in range(3))


def atan_bounds(d):
    # For atan(1/d), stop at a negative term for the lower bound and at
    # the next positive term for the upper bound. Here d is 5 or 239.
    lo = sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(16))
    return lo, lo + F(1, 33*d**33)


a, b = atan_bounds(5)
c, d = atan_bounds(239)
PILO, PIHI = 16*a-4*d, 16*b-4*c  # Machin's identity


def partial_cos(x, last):
    term = F(1)
    total = term
    for k in range(1, last+1):
        term *= -x*x / ((2*k-1)*(2*k))
        total += term
    return total


def cos_bracket(k):
    # Only needed at angles below 45 degrees. The terms decrease in size.
    require(type(k) is int and 0 < k < 45*SCALE, 'angle out of scope')
    t = F(k, 180*SCALE)
    lo, hi = partial_cos(t*PIHI, 9), partial_cos(t*PILO, 10)
    require(0 < lo < hi < 1, 'cosine enclosure failed')
    return lo, hi


def homogeneous(line):
    v = tuple(F(token) for token in line.split(','))
    require(len(v) == 3, 'bad reference row')
    w = lcm(*(q.denominator for q in v))
    return tuple(int(q*w) for q in v) + (w,)


def hull_test(points, faces, unit):
    """Certify a complete hull. Return squared inradius and radial error."""
    n = len(points)
    require(n >= 4, 'too few points')
    err = F(0)
    for p in points:
        require(len(p) == 4 and all(type(x) is int for x in p)
                and p[3] > 0 and dot(p, p) > 0, 'bad homogeneous vector')
        err = max(err, abs(F(dot(p, p), p[3]**2)-1))
    require(err == 0 if unit else err < F(1, 10**12), 'bad unit length')
    require(len(faces) == 2*n-4, 'face count')
    triples = set()
    edges = Counter()
    vertices = set()
    best = None
    for face in faces:
        require(len(face) == 3 and all(type(i) is int for i in face), 'bad face')
        i, j, k = sorted(face)
        require(0 <= i < j < k < n and (i,j,k) not in triples,
                'bad face ID or duplicate')
        triples.add((i,j,k))
        vertices.update((i,j,k))
        edges.update(((i,j),(j,k),(i,k)))
        A, B, C = points[i], points[j], points[k]
        normal = cross(delta(A,B), delta(A,C))
        h = dot(A,normal)
        require(h != 0, 'degenerate triangle or plane through origin')
        if h < 0:
            h, normal = -h, tuple(-x for x in normal)
        for t, P in enumerate(points):
            gap = h*P[3] - A[3]*dot(P,normal)
            if t == i or t == j or t == k:
                require(gap == 0, 'incidence')
            else:
                require(gap > 0, 'not a strict supporting triangle')
        r2 = F(h*h, A[3]**2 * dot(normal,normal))
        best = r2 if best is None else min(best,r2)
    require(len(vertices) == n and len(edges) == 3*n-6 and
            all(x == 2 for x in edges.values()), 'edge/vertex check')
    return best, err


def enclose(support2, err, upper):
    # sqrt(support2) is the minimum support for the supplied rational hull.
    # Normalizing all its points moves that minimum support by at most err.
    # Prove that the radius after normalization lies in (upper-1, upper).
    clo, _ = cos_bracket(upper-1)
    _, chi = cos_bracket(upper)
    require(0 < chi+err < clo-err, 'bad cosine bounds')
    require((chi+err)**2 < support2, 'upper radius bound failed')
    require(support2 < (clo-err)**2, 'lower radius bound failed')


def hole_test(points, v, k):
    # Additional direct witness: the ray v is missed by every OLD cap at k.
    require(len(v) == 3 and all(type(x) is int for x in v) and
            dot(v,v) > 0, 'bad old hole direction')
    lower, _ = cos_bracket(k)
    for p in points:
        s = dot(p,v)
        if s > 0:
            require(s*s < lower**2 * dot(p,p) * dot(v,v),
                    'old direction not certified uncovered')


def angle_string(k):
    return f'{k//SCALE}.{k%SCALE:09d}'


def check_case(folder):
    n = int(folder.name)
    meta = json.loads((folder/'bounds.json').read_text())
    raw = (folder/'reference.csv').read_bytes()
    require(sha256(raw).hexdigest() == meta['reference_sha256'],
            'reference data hash mismatch')
    baseline = [homogeneous(row) for row in raw.decode('ascii').splitlines()]
    def rows(name):
        return [tuple(map(int,t.split())) for t in
                (folder/name).read_text().splitlines()]
    points = rows('centers.txt')
    require(len(baseline) == len(points) == n, 'wrong point count')
    s0, e0 = hull_test(baseline, rows('reference_faces.txt'), False)
    s1, e1 = hull_test(points, rows('faces.txt'), True)
    a0, a1 = meta['old_upper_ndeg'], meta['new_upper_ndeg']
    tab = meta['table_ndeg']
    require(all(type(v) is int for v in (a0,a1,tab)), 'non-integer endpoint')
    enclose(s0,e0,a0)
    enclose(s1,e1,a1)
    require(a1 < a0-1 and a1 <= tab-100 and tab-100 < a0 <= tab
            and tab % 100 == 0, 'improvement or reference rounding failed')
    hole_test(baseline, meta['old_hole_ray'], a0-1)
    require(str(s1) == meta['inradius_squared'], 'wrong exact inradius')
    return n,a0,a1,s1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts', nargs='*', type=int)
    parser.add_argument('--root', type=Path, default=HERE/'cases')
    args = parser.parse_args()
    sizes = args.counts or sorted(int(d.name) for d in args.root.iterdir()
                                  if d.is_dir() and d.name.isdigit())
    require(len(sizes) > 0, 'no cases')
    total = 0
    for n in sizes:
        _, a0, a1, _ = check_case(args.root/str(n))
        total += 2*n-4
        print(f'PASS {n:3d}  new < {angle_string(a1)} deg; '
              f'old > {angle_string(a0-1)} deg; '
              f'gain > {angle_string(a0-a1-1)} deg')
    print(f'PASS {len(sizes)} cases. {total} new and {total} reference facets.')


if __name__ == '__main__':
    main()
