"""General spin rank k: <S'||Theta^k||S> = (-1)^(k+S'-S) sqrt(2S+1) prod_j L_j.

Operators are built as matrices in the full Fock space (block alpha/beta
ordering, as hexpr_csf_to_dets) by coupling one-orbital spherical tensors in
Sasaki's chain order Theta_j = (h_j Theta_{j-1})^{theta_j}.  Chains up to four
orbitals and final rank 0, 1, 2 are tested on 4 orbitals, all electron numbers
and all spin pairs.  Also checks the closed 6j form of L_j on an orbital with
no operator (eq. tail in the spin formulation):

  L_j = (-1)^(Psi_{j-1}+Phi_j+theta+f_j) sqrt([Psi_j][Phi_{j-1}])
        { Psi_j Psi_{j-1} f_j ; Phi_{j-1} Phi_j theta }

Usage: python rankk_check.py [NORB]      (4 or more; default 4; exit status 0 = PASS)
"""
import sys, os, itertools
from math import sqrt
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rank1_proto import (cg, threej, sixj, hmlkva, chain_product, csf_space,
                         csf_vectors, OP_UNITY, OP_A, OP_C, OP_CAT, OP_CAS,
                         EMPTY, UP, DOWN, FULL)
import hexpr

NORB = int(sys.argv[1]) if len(sys.argv) > 1 else 4
DIM = 1 << (2 * NORB)

def cre_mat(i):
    m = np.zeros((DIM, DIM))
    for d in range(DIM):
        if not d >> i & 1:
            m[d | 1 << i, d] = (-1) ** bin(d & ((1 << i) - 1)).count("1")
    return m

CRE = {}
for p in range(NORB):
    CRE[p, 1] = cre_mat(p)            # alpha
    CRE[p, -1] = cre_mat(NORB + p)    # beta

def adag(p):   # spin-1/2 tensor, components m2 = +1, -1 (doubled)
    return {1: CRE[p, 1], -1: CRE[p, -1]}

def atil(p):   # a~_{+1/2} = a_beta, a~_{-1/2} = -a_alpha
    return {1: CRE[p, -1].T.copy(), -1: -CRE[p, 1].T.copy()}

def couple(A, ja, B, jb, K):
    """(A B)^K, A on the left; ja, jb, K doubled."""
    out = {}
    for M in range(-K, K + 1, 2):
        s = np.zeros((DIM, DIM))
        for ma, a in A.items():
            mb = M - ma
            if mb in B:
                c = cg(ja, ma, jb, mb, K, M)
                if c:
                    s = s + c * (a @ B[mb])
        out[M] = s
    return out

# one-orbital operators: code -> (builder(p) -> tensor, doubled rank)
def one_orb(code, p):
    if code == OP_A:   return atil(p), 1
    if code == OP_C:   return adag(p), 1
    if code == OP_CAT: return couple(adag(p), 1, atil(p), 1, 2), 2
    if code == OP_CAS: return couple(adag(p), 1, atil(p), 1, 0), 0
    raise ValueError

def chain_operator(ops):
    """ops: list of (orbital ascending, code, theta mult) -> (tensor, doubled k)."""
    T, k = None, 0
    for p, code, th in ops:
        h, jh = one_orb(code, p)
        if T is None:
            assert th - 1 == jh
            T, k = h, jh
        else:
            T, k = couple(h, jh, T, k, th - 1), th - 1
    return T, k

def chains():
    """A spread of chains with final rank 0, 1, 2."""
    out = []
    o = list(range(NORB))
    # four single operators on distinct orbitals, two a+ and two a~
    for codes in itertools.permutations([OP_A, OP_A, OP_C, OP_C]):
        if len(set(codes)) < 2:
            continue
        for th2 in (1, 3):
            for th3 in ((2,) if th2 == 1 else (2, 4)):
                for th4 in range(abs(th3 - 2) + 1, th3 + 2 + 1, 2):
                    out.append([(o[0], codes[0], 2), (o[1], codes[1], th2),
                                (o[2], codes[2], th3), (o[3], codes[3], th4)])
    # spin densities on two orbitals: ([a+a~]^1_j [a+a~]^1_i)^K, K = 0, 1, 2
    for K in (1, 3, 5):
        out.append([(o[0], OP_CAT, 3), (o[2], OP_CAT, K)])
    # mixed: a~_i, [a+a~]^1_j, a+_l
    for th2 in (2, 4):
        for th3 in range(abs(th2 - 2) + 1, th2 + 2 + 1, 2):
            out.append([(o[0], OP_A, 2), (o[1], OP_CAT, th2), (o[3], OP_C, th3)])
    return [list(dict.fromkeys(map(tuple, c))) for c in out]

def run():
    hexpr.init()
    ratio = defaultdict(set)
    worst_we = 0.0
    seen = set()
    for ch in chains():
        T, k = chain_operator(ch)
        ops = {p: (code, th) for p, code, th in ch}
        for nel in range(1, 2 * NORB):
            smax = min(nel, 2 * NORB - nel)
            sp = {s: l for s in range(smax % 2, smax + 1, 2) if (l := csf_space(NORB, nel, s))}
            vec = {}
            for s2, lst in sp.items():
                for ms2 in range(-s2, s2 + 1, 2):
                    v = csf_vectors(NORB, lst, ms2)
                    arr = np.zeros((len(v), DIM))
                    for i, d in enumerate(v):
                        for det, c in d.items():
                            arr[i, det] = c
                    vec[s2, ms2] = arr
            for sk in sp:
                for sb in sp:
                    if abs(sb - sk) > k or sb + sk < k:
                        continue
                    # all M', m, M at once
                    Rs = defaultdict(list)
                    for mk in range(-sk, sk + 1, 2):
                        for m in range(-k, k + 1, 2):
                            mb = mk + m
                            if abs(mb) > sb:
                                continue
                            t = (-1) ** ((sb - mb) // 2) * threej(sb, -mb, k, m, sk, mk)
                            X = vec[sb, mb] @ T[m] @ vec[sk, mk].T
                            if abs(t) > 1e-12:
                                Rs[0].append(X / t)
                            else:
                                worst_we = max(worst_we, np.abs(X).max())
                    R = Rs[0][0]
                    for r in Rs[0][1:]:
                        worst_we = max(worst_we, np.abs(r - R).max())
                    for ib, bra in enumerate(sp[sb]):
                        for ik, ket in enumerate(sp[sk]):
                            c = chain_product(bra, ket, ops)
                            if abs(R[ib, ik]) < 1e-12 and abs(c) < 1e-12:
                                continue
                            if abs(c) < 1e-12 or abs(R[ib, ik]) < 1e-12:
                                ratio[k].add("MISMATCH")
                                continue
                            expect = (-1) ** ((k + sb - sk) // 2) * sqrt(sk + 1)
                            ratio[k].add(float(round(R[ib, ik] / c / expect, 9)))
                            seen.add((k, sb, sk))
    print(f"norb={NORB}, {len(chains())} chains")
    print(f"Wigner-Eckart consistency: {worst_we:.1e}")
    for k, v in sorted(ratio.items()):
        sp_pairs = sorted((b, a) for kk, b, a in seen if kk == k)
        print(f"  k={k/2:g}: R / ((-1)^(k+S'-S) sqrt(2S+1) prod L) = {sorted(v, key=str)}"
              f"   ({len(sp_pairs)} (2S',2S) combinations)")
    return sorted(ratio) == [0, 2, 4] and worst_we < 1e-12 and all(
        not isinstance(x, str) and abs(x - 1.0) < 1e-8 for v in ratio.values() for x in v)

def check_tail_6j():
    """Closed 6j form of L_j for an operator-free orbital, all theta."""
    worst, n = 0.0, 0
    sp = {EMPTY: 0, UP: 1, DOWN: 1, FULL: 0}
    for g, f in [(EMPTY, EMPTY), (FULL, FULL), (UP, UP), (UP, DOWN), (DOWN, UP), (DOWN, DOWN)]:
        for theta in (1, 3, 5):
            for psi in range(1, 12):
                for phi in range(1, 12):
                    v = hmlkva(g, f, OP_UNITY, psi, phi, theta, theta)
                    psi0 = psi if g in (EMPTY, FULL) else (psi - 1 if g == UP else psi + 1)
                    phi0 = phi if f in (EMPTY, FULL) else (phi - 1 if f == UP else phi + 1)
                    if psi0 <= 0 or phi0 <= 0:
                        continue
                    # doubled spins
                    P, P0, F, F0, t, s = psi - 1, psi0 - 1, phi - 1, phi0 - 1, theta - 1, sp[g]
                    e = (P0 + F + t + s) // 2
                    w = (-1) ** e * sqrt(psi * phi0) * sixj(P, P0, s, F0, F, t)
                    worst = max(worst, abs(v - w)); n += 1
    print(f"6j form of operator-free L_j: max |diff| = {worst:.1e} over {n} cases")
    return n > 0 and worst < 1e-12

if __name__ == "__main__":
    ok = all([check_tail_6j(), run()])
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
