#!/usr/bin/env python3
"""Export approximate unit vectors and longitude/latitude. No sky epoch assumed.
Research direction: Steve Altes and Remy Altes. Work: Perplexity Computer.
"""
from math import atan2, degrees, hypot
import argparse
import csv
import json
import sys
import icosa as I
import verify as V


def export(n,stream):
    folder=V.HERE/'cases'/str(n)
    if folder.exists():
        points=[tuple(map(int,line.split()[:3])) for line in
                (folder/'centers.txt').read_text().splitlines()]
    else:
        obj=json.loads((I.ROOT/f'{n}.json').read_text())
        points,_=I.rays(obj['seeds'],n)
    V.require(len(points)==n,'count')
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(['id','x','y','z','longitude_deg','latitude_deg'])
    for j,(x,y,z) in enumerate(points):
        d=hypot(x,y,z)
        longitude=round(degrees(atan2(y,x))%360,12)%360
        latitude=degrees(atan2(z,hypot(x,y)))
        w.writerow([j,*[f'{a/d:.17g}' for a in (x,y,z)],f'{longitude:.12f}',f'{latitude:.12f}'])


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('n',type=int)
    ap.add_argument('--out',type=argparse.FileType('w'),default=sys.stdout)
    args=ap.parse_args()
    export(args.n,args.out)
