#!/usr/bin/env python3
"""Recheck the complete results table and the numerical corollaries, offline.
Research direction: Steve Altes and Remy Altes. All work: Perplexity Computer.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import csv
import io
import json

import compare as B
import icosa as I
import verify as V

SMALL = [85,87,93,95,100,102,106,115,116,120,127]
EXTRA = [7262,7652,7662]
HEADER = ['n','class','previous_layouts','best_table_degrees',
          'old_strict_lower_deg','new_strict_upper_deg','strict_gain_deg',
          'seed_i','seed_j','strip_length','turn','schedule']


def ft_check(r,b):
    # The classical Fejes Toth theorem gives cos(r) <= cot(omega_n)/sqrt(3).
    # Show n=b-1 is ruled out, and n=b is NOT ruled out by that inequality.
    lo,hi = V.cos_bracket(r)
    n = b-1
    up = V.partial_cos(F(n,6*n-12)*V.PILO,10)
    V.require(0<up<1 and 3*lo**2*(1-up**2)>up**2,'FT lower count failed')
    down = V.partial_cos(F(b,6*b-12)*V.PIHI,9)
    V.require(0<down<1 and 3*hi**2*(1-down**2)<down**2,'FT transition failed')
    print(f'PASS at {V.angle_string(r)} degrees the Fejes Toth bound requires at least {b}.')


def audit(write=False):
    rows = B.table()
    refs = json.loads((V.HERE/'old_holes.json').read_text())
    files = sorted(p for p in (V.HERE/'cases').iterdir() if p.name.isdigit())
    V.require(sorted(int(p.name) for p in files)==SMALL,'missing small case')
    big = sorted(int(t.stem) for t in I.ROOT.glob('*.json'))
    paired = set(big) & rows.keys()
    V.require(len(paired)==146 and sorted(set(big)-paired)==EXTRA,'large case list')
    V.require({n for n in rows if n>=7682}<=paired,'large tail incomplete')
    V.require(set(refs)=={s for n in paired for s in rows[n]}
              =={p.name for p in B.OLD.glob('*.txt')} and len(refs)==169,
              'missing old data')
    output = io.StringIO()
    writer = csv.writer(output,lineterminator='\n')
    writer.writerow(HEADER)
    angles = {}
    previous = {}
    def record(n,kind,num,tab,low,high,recipe):
        angles[n] = high
        if num:
            previous[n] = low
            V.require(high<low,'no advantage')
        v = lambda x: V.angle_string(x) if x is not None else ''
        writer.writerow([n,kind,num,v(tab),v(low),v(high),v(low-high if num else None),
                         *recipe])
    for n in SMALL:
        folder = V.HERE/'cases'/str(n)
        _,a0,a1,_ = V.check_case(folder)
        k = json.loads((folder/'bounds.json').read_text())['table_ndeg']
        record(n,'unrestricted',1,k,a0-1,a1,['']*5)
    print('PASS 11 unrestricted strict comparisons.',flush=True)
    orbits=0
    for index,n in enumerate(big,1):
        design = json.loads((I.ROOT/f'{n}.json').read_text())
        size,high,table,_ = I.certify(design)
        V.require(n==size and ((table is not None)==(n in paired)),'size or table flag')
        k = B.compare(n,design,rows[n],refs) if n in paired else None
        orbits += len(design['face_orbits'])
        record(n,'icosahedral',len(rows.get(n,{})),table,k,high,design['construction'])
        if index%20==0 or n in (7262,7652,7682,18752,78032):
            print(f'PASS {index}/{len(big)} through n={n}',flush=True)
    for m in range(16,52):
        a = json.loads((I.ROOT/f'{30*m*m+2}.json').read_text())['construction']
        V.require(a[:4]==[m+6,m-6,6,-1],'diagonal family recipe')
    ft_check(1490000000,7153)
    ft_check(1449774600,7556)
    for n,r,err in [(100,12935000000,F(5)),(115,12050000000,F(15,100)),
                    (7262,1490000000,F(7,2)),(7652,1449774500,F(1,2)),
                    (7662,1449774500,F(5))]:
        V.require(angles[n]+err*V.SCALE/3600<r,'aiming error')
        if n in (100,115):
            V.require(r<previous[n],'old layout did not miss')
    V.require(angles[7262]<1490000000 and angles[7652]<previous[7682]
              and angles[7662]<previous[7682],'astronomy comparisons')
    V.require((7262-7153)*10000 < 153*7153,'percentage rounding')
    V.require((7682-7262)*10000 in range(546*7682,548*7682),'count difference')
    where = V.HERE/'results.csv'
    if write:
        where.write_text(output.getvalue())
    V.require(where.read_text()==output.getvalue(),'results.csv mismatch')
    print(f'PASS {len(angles)} designs, {len(previous)} matched counts, '
          f'{len(refs)+len(SMALL)} previous layouts. All rows reproduced.')
    print(f'PASS {sum(angles)} new points, {2*sum(angles)-4*len(angles)} new facets, '
          f'{orbits} large face representatives.')
    print('PASS 36 diagonal sizes, margins, 7153 <= M(1.49 deg) <= 7262.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--write',action='store_true',help='regenerate results.csv after checking')
    audit(ap.parse_args().write)
