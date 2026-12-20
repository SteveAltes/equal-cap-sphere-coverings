#!/usr/bin/env python3
"""Rebuild the two telescope comparisons offline using the paper's verifiers.

Research direction: Steve Altes and Remy Altes.
Mathematics, code and verification: Perplexity Computer.
"""
from fractions import Fraction
import json
import audit
import compare
import icosa
import unpack
import verify


def main():
    unpack.prepare()
    scale = verify.SCALE  # integer billionths of a degree per degree
    upper = {}
    designs = {}
    for n in (7262, 7652, 7682):
        designs[n] = json.loads((icosa.ROOT / f"{n}.json").read_bytes())
        size, upper[n], _, faces = icosa.certify(designs[n])
        verify.require(size == n, "Wrong number of directions")
        print(f"PASS {size:,} new centers, {faces:,} facets, "
              f"radius < {verify.angle_string(upper[n])} deg.")
    witnesses = json.loads((verify.HERE / "old_holes.json").read_bytes())
    old = compare.compare(7682, designs[7682], compare.table()[7682], witnesses)
    print(f"PASS 7,682 archived centers, radius > {verify.angle_string(old)} deg.")
    radius = 1_449_700_000
    margin = Fraction(26, 100) * scale / 3600
    verify.require(upper[7652] + margin < radius < old - margin,
                   "Common-field-radius test failed")
    print("PASS at 1.4497 deg: 7,652 cover, archived 7,682 miss a direction.")
    print("PASS both conclusions survive pointing errors up to 0.26 arcsecond.")
    radius = 1_490_000_000
    verify.require(upper[7262] + Fraction(7, 2) * scale / 3600 < radius,
                   "Pointing margin failed")
    audit.ft_check(radius, 7153)
    verify.require(Fraction(7262 - 7153, 7153) < Fraction(153, 10_000),
                   "Percentage ceiling failed")
    print("PASS at 1.49 deg: 7,153 <= minimum <= 7,262.")
    print("PASS the 7,262-center design tolerates 3.5 arcseconds of pointing error.")


if __name__ == "__main__":
    main()
