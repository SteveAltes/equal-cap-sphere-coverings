#!/usr/bin/env python3
"""Optional: independently regenerate the table extract and old hole witnesses.
Research direction: Steve Altes and Remy Altes. Work: Perplexity Computer.
"""
import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
from html import unescape
import json
from pathlib import Path
import re
from zipfile import ZipFile

import compare as B
import icosa as I
import verify as V


def published(html):
    block = unescape(html).split('id="icov"',1)[1].split('</table>',1)[0]
    rows = re.findall(r'<td>\s*(\d+)\s*</td>\s*<td>\s*([\d.]+)°\s*</td>\s*'
                      r'<td>\s*(\d+)\s*</td>\s*<td>\s*(\d+)\s*</td>',block)
    V.require(len(rows)==267,'unexpected table size')
    return [(int(n),int(i),int(j),angle) for n,angle,i,j in rows]


def proposed_ray(raw,n):
    import numpy as np
    from scipy.spatial import ConvexHull
    g = ((np.array(I.GROUP)@np.array([1.,np.sqrt(5)]))/4).reshape(-1,3,3)
    x = np.array([list(map(float,t.split(','))) for t in raw.decode().splitlines()])
    q = (g@x.T).transpose(0,2,1).reshape(-1,3)
    idx = np.unique(q.round(9),axis=0,return_index=True)[1]
    V.require(len(idx)==n,'approximate orbit expansion')
    p = q[idx]
    eq = ConvexHull(p/np.linalg.norm(p,axis=1,keepdims=True)).equations
    y = eq[np.argmax(eq[:,3]),:3]
    return [round(10**15*float(t)) for t in y]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path,help='SloaneData.zip')
    ap.add_argument('html',type=Path,help='original HTML of cohn.mit.edu/sloane/')
    ap.add_argument('--out',type=Path,default=V.HERE/'replayed_reference')
    args = ap.parse_args()
    V.require(sha256(args.archive.read_bytes()).hexdigest()==B.ARCHIVE,'archive hash')
    data = published(args.html.read_text())
    prev = args.out/'previous'
    prev.mkdir(parents=True,exist_ok=True)
    with (args.out/'icosahedral_table.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['n','i','j','published_degrees'])
        w.writerows(data)
    targets = {int(p.stem) for p in I.ROOT.glob('*.json')}
    records = {}
    with ZipFile(args.archive) as z:
        for n,i,j,angle in data:
            if n not in targets:
                continue
            name = f'icov3-{n}-{i}-{j}.txt'
            raw = z.read('SloaneData/'+name)
            (prev/name).write_bytes(raw)
            ray = proposed_ray(raw,n)
            lower = int(F(angle)*V.SCALE)-100
            try:
                B.hole(raw,n,ray,lower)
            except ValueError:
                lower -= 100
                B.hole(raw,n,ray,lower)
            records[name] = dict(sha256=sha256(raw).hexdigest(),ray=ray,lower_ndeg=lower)
            print('PASS',name,V.angle_string(lower),flush=True)
    (args.out/'old_holes.json').write_text(json.dumps(records,indent=1)+'\n')
    print('Verified',len(records),'explicit witnesses.')


if __name__=='__main__':
    main()
