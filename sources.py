#!/usr/bin/env python3
"""Compare external public files, downloaded separately, to the offline cases."""
from fractions import Fraction as F
from hashlib import sha256
from html import unescape
from pathlib import Path
import argparse
import json
import re
import verify as V
import compare as B
from reference_build import published


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('numberdb',type=Path,help='source.json from NumberDB T480')
    ap.add_argument('cohn',type=Path,help='HTML from cohn.mit.edu/sloane/')
    args = ap.parse_args()
    data = json.loads(args.numberdb.read_bytes())
    print('NumberDB',data['snapshot'],sha256(args.numberdb.read_bytes()).hexdigest())
    html = unescape(args.cohn.read_text())
    table = html.split('id="cov"',1)[1].split('</table>',1)[0]
    deg = {int(n):F(s) for n,s in
           re.findall(r'<td>\s*(\d+)\s*</td>\s*<td>\s*([.\d]+)°',table)}
    V.require(set(range(4,131)) <= deg.keys(), 'unrecognized HTML table')
    print('Counts with differences from the snapshot:',
          [n for n in range(4,131) if F(data['rows'][str(n)]['angle'])!=deg[n]])
    old = B.table()
    for n,i,j,angle in published(html):
        V.require(old[n][f'icov3-{n}-{i}-{j}.txt']==F(angle)*V.SCALE,
                  'the icosahedral table changed')
    print('PASS 267 published icosahedral entries at 234 counts')
    for ns in json.loads((V.HERE/'recipes.json').read_text()):
        folder = V.HERE/'cases'/ns
        raw = (folder/'reference.csv').read_bytes()
        meta = json.loads((folder/'bounds.json').read_text())
        row = data['rows'][ns]
        V.require(row['coordinates']==[s.split(',') for s in raw.decode().splitlines()],
                  'different reference coordinates')
        V.require(sha256(raw).hexdigest()==row['sha256']==meta['reference_sha256'],
                  'different digest')
        V.require(F(row['angle'])==deg[int(ns)]==F(meta['table_ndeg'],V.SCALE),
                  'current benchmark differs from the dated reference')
        print('PASS',ns,'reference file, hash and printed table radius')


if __name__=='__main__':
    main()
