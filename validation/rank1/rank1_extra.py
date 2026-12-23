"""Two identities for the rank-1 product form, R = (-1)^(1+S'-S) sqrt(2S+1) prod L
(rank1_proto.py, no C evaluator), for every CSF pair of NORB orbitals:
 (1) adjoint:      R(ket,bra,q,p) = (-1)^(S'-S) R(bra,ket,p,q)
 (2) total spin:   sum_p R(I,I,p,p) = -sqrt2 sqrt(S(S+1)(2S+1))
Usage: python rank1_extra.py [NORB]      (default 4; exit status 0 = PASS)
"""
import sys
from math import sqrt
from collections import defaultdict
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rank1_proto import csf_space, chain_for, chain_product

def R(bra, ket, p, q, sb, sk):
    ops, s = chain_for(p, q, 2)
    return (-1) ** (1 + (sb - sk) // 2) * sqrt(sk + 1) * s * chain_product(bra, ket, ops)

norb = int(sys.argv[1]) if len(sys.argv) > 1 else 4
adj = defaultdict(set)
spin = defaultdict(set)
for nel in range(1, 2 * norb):
    smax = min(nel, 2 * norb - nel)
    sp = {s: csf_space(norb, nel, s) for s in range(smax % 2, smax + 1, 2)}
    for sk, kl in sp.items():
        for sb, bl in sp.items():
            if abs(sb - sk) > 2:
                continue
            for bra in bl:
                for ket in kl:
                    for p in range(norb):
                        for q in range(norb):
                            a, b = R(bra, ket, p, q, sb, sk), R(ket, bra, q, p, sk, sb)
                            if abs(a) > 1e-12 or abs(b) > 1e-12:
                                adj[sb, sk].add(round(b / a, 10) if abs(a) > 1e-12 else "zero/nonzero")
        for ket in kl:
            if sk:
                t = sum(R(ket, ket, p, p, sk, sk) for p in range(norb))
                s = sk / 2
                spin[sk].add(round(t / sqrt(s * (s + 1) * (2 * s + 1)), 10))
print("adjoint  R(ket,bra,q,p)/R(bra,ket,p,q):")
for k, v in sorted(adj.items()):
    print(f"   2S'={k[0]} 2S={k[1]}: {sorted(v, key=str)}")
print("total spin  sum_p R(I,I,p,p) / sqrt(S(S+1)(2S+1)):")
for k, v in sorted(spin.items()):
    print(f"   2S={k}: {sorted(v)}")
ok = bool(adj) and bool(spin)
ok &= all(isinstance(x, float) and abs(x - (-1) ** ((sb - sk) // 2)) < 1e-9
          for (sb, sk), v in adj.items() for x in v)
ok &= all(abs(x + sqrt(2)) < 1e-9 for v in spin.values() for x in v)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
