#!/usr/bin/env python3
"""Deliberate corruptions and controls for the orbit proof.
Research direction: Steve Altes and Remy Altes. Work: Perplexity Computer.
"""
from copy import deepcopy
import json
import icosa as I
import compare as B
import verify as V
from checks import reject


def main():
    data=json.loads((I.ROOT/'1572.json').read_text())
    V.require(I.certify(data)==I.certify(data,True),'unpruned disagreement')
    scaled=deepcopy(data)
    for k,v in enumerate(scaled['seeds']):
        if type(v) is list:
            scaled['seeds'][k]=[q*(10**28+k+1) for q in v]
    scaled['face_orbits']=[list(reversed(t)) for t in reversed(data['face_orbits'])]
    V.require(I.certify(data)==I.certify(scaled),'orbit scaling or orientation')
    print('PASS unpruned agreement, exact scaling and orientation')
    reject('unknown axis',I.rays,[11],11)
    reject('zero ray',I.rays,[[0,0,0]],60)
    reject('duplicate orbits',I.rays,[12,12],24)
    reject('axis pretending to be generic',I.rays,[[1,1,1]],60)
    reject('nonintegral seed',I.rays,[[1,2,3.2]],60)
    d=data['face_orbits']
    for name,faces in [('omitted orbit',d[1:]),('doubled orbit',[d[1]]+d[1:]),
                       ('negative vertex',[[-1,0,1]]+d[1:]),
                       ('repeated vertex',[[0,0,1]]+d[1:]),
                       ('unrelated points',[[0,1,2]]+d[1:])]:
        reject(name,I.certify,dict(data,face_orbits=faces))
    for j in (-1,1):
        reject('wrong angular bin',I.certify,dict(data,upper_ndeg=data['upper_ndeg']+j))
    old=(B.OLD/'icov3-7682-16-16.txt').read_bytes()
    reject('old hole on an axis center',B.hole,old,7682,[1,0,0],1449774500)
    for a,b in [(0,0),(0,-1),(0,1),(5,0),(-1,0),(-2,1),(2,-1),
                (9,-4),(-9,4),(10**70,1),(-10**70,1)]:
        V.require(B.positive(a,b)==(a*10**80+b*I.R>0),'quadratic sign')
    print('PASS quadratic signs')


if __name__=='__main__':
    main()
