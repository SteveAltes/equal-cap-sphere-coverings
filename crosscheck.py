#!/usr/bin/env python3
"""Compare the all-triples GMP computation to the certified rational values."""
import argparse
import json
import subprocess
from pathlib import Path
from math import comb
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE/'cases')
    root = ap.parse_args().root
    sizes = sorted(int(p.name) for p in root.iterdir()
                   if p.is_dir() and p.name.isdigit())
    if not sizes:
        raise ValueError('no cases')
    total = 0
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/'polar')
        subprocess.run(['g++','-std=c++17','-O3',str(HERE/'polar.cpp'),
                        '-lgmpxx','-lgmp','-o',exe],check=True)
        for n in sizes:
            f = root/str(n)
            raw = subprocess.check_output([exe,str(f/'centers.txt')],text=True)
            count, tested, singular, feasible, q = raw.split()
            expected = json.loads((f/'bounds.json').read_text())['inradius_squared']
            if (int(count)!=n or int(tested)!=comb(n,3) or
                int(feasible)!=2*n-4 or q!=expected):
                raise ValueError(f'polar mismatch at N={n}')
            print(f'PASS {n:3d}  {tested:>6s} triples, {singular} singular, '
                  f'{feasible} feasible, exact fraction matches',flush=True)
            total += int(tested)
    print(f'PASS {len(sizes)} cases. {total} triples tested.')


if __name__=='__main__':
    main()
