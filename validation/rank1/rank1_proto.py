"""Rank-1 one-electron operators in hexpr's per-orbital product form: the
formulation in Python, independent of the C evaluator.

L_j is a port of hmlkva (c/src/loopgen/expr_tree.c) with its own 9j symbols.
The product of L_j over ALL orbitals (no loop closing) is compared with
determinant matrix elements of Sasaki's (a+_p a~_q)^k_m, built from hexpr's
csf2det, for k = 0 (the spin-free case) and k = 1:

  <S'||(a+_p a~_q)^k||S> = (-1)^(k+S'-S) sqrt(2S+1) sigma_pq prod_j L_j.

The other scripts of this directory import the functions defined here.
Usage: python rank1_proto.py [NORB]      (default 3; exit status 0 = PASS)
"""
import sys, itertools
from math import factorial, sqrt
from collections import defaultdict
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import hexpr

# ------------------------------------------------------------ angular momentum
# all j arguments are DOUBLED integers (2j)
def _f(n):
    return factorial(n)

def _delta(a, b, c):
    if (a + b + c) % 2 or a + b < c or a + c < b or b + c < a:
        return None
    return sqrt(_f((a + b - c) // 2) * _f((a - b + c) // 2) * _f((-a + b + c) // 2)
                / _f((a + b + c) // 2 + 1))

def sixj(a, b, c, d, e, f):
    ds = [_delta(a, b, c), _delta(a, e, f), _delta(d, b, f), _delta(d, e, c)]
    if any(x is None for x in ds):
        return 0.0
    al = [(a + b + c) // 2, (a + e + f) // 2, (d + b + f) // 2, (d + e + c) // 2]
    be = [(a + b + d + e) // 2, (b + c + e + f) // 2, (a + c + d + f) // 2]
    s = 0.0
    for t in range(max(al), min(be) + 1):
        den = 1
        for x in al: den *= _f(t - x)
        for x in be: den *= _f(x - t)
        s += (-1) ** t * _f(t + 1) / den
    return ds[0] * ds[1] * ds[2] * ds[3] * s

def ninej(a, b, c, d, e, f, g, h, i):
    lo = max(abs(a - i), abs(d - h), abs(b - f))
    hi = min(a + i, d + h, b + f)
    s = 0.0
    for x in range(lo, hi + 1, 2):
        s += (-1) ** x * (x + 1) * sixj(a, b, c, f, i, x) * sixj(d, e, f, b, x, h) \
             * sixj(g, h, i, x, a, d)
    return s

def cg(j1, m1, j2, m2, J, M):
    """<j1 m1 j2 m2 | J M>, doubled arguments, Condon-Shortley."""
    if m1 + m2 != M or abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return 0.0
    if _delta(j1, j2, J) is None:
        return 0.0
    pre = sqrt((J + 1) * _f((j1 + j2 - J) // 2) * _f((j1 - j2 + J) // 2)
               * _f((-j1 + j2 + J) // 2) / _f((j1 + j2 + J) // 2 + 1))
    pre *= sqrt(_f((J + M) // 2) * _f((J - M) // 2) * _f((j1 - m1) // 2)
                * _f((j1 + m1) // 2) * _f((j2 - m2) // 2) * _f((j2 + m2) // 2))
    s = 0.0
    for k in range(0, j1 + j2 + 2):
        args = [k, (j1 + j2 - J) // 2 - k, (j1 - m1) // 2 - k, (j2 + m2) // 2 - k,
                (J - j2 + m1) // 2 + k, (J - j1 - m2) // 2 + k]
        if any(x < 0 for x in args):
            continue
        den = 1
        for x in args: den *= _f(x)
        s += (-1) ** k / den
    return pre * s

def threej(j1, m1, j2, m2, j3, m3):
    return (-1) ** ((j1 - j2 - m3) // 2) / sqrt(j3 + 1) * cg(j1, m1, j2, m2, j3, -m3)

# ------------------------------------------------------------ hmlkva port
EMPTY, UP, DOWN, FULL = 1, 2, 3, 4
OP_UNITY, OP_A, OP_C, OP_AAS, OP_CAS, OP_CAT, OP_CCS, OP_CAA, OP_CCA, OP_CCAA = range(1, 11)
REPR_STATE = [0, 1, 2, 2, 1]
REPR_OP = [0, 1, 2, 2, 1, 1, 3, 1, 2, 2, 1, 1, 3, 1]
STATE_CLASS = [0, EMPTY, UP, UP, FULL]
R2, R3 = sqrt(2.0), sqrt(3.0)
MEL = {(EMPTY, OP_UNITY, EMPTY): 1, (EMPTY, OP_A, UP): R2, (EMPTY, OP_AAS, FULL): R2,
       (FULL, OP_UNITY, FULL): 1, (FULL, OP_C, UP): -R2, (FULL, OP_CAS, FULL): -R2,
       (FULL, OP_CCS, EMPTY): R2, (FULL, OP_CCA, UP): 1, (FULL, OP_CCAA, FULL): 1,
       (UP, OP_UNITY, UP): R2, (UP, OP_A, FULL): R2, (UP, OP_C, EMPTY): R2,
       (UP, OP_CAS, UP): -1, (UP, OP_CAT, UP): R3, (UP, OP_CAA, FULL): -1}

def matrix_el(gf, hf, ff):
    return MEL.get((STATE_CLASS[gf], hf, STATE_CLASS[ff]), 0.0)

def hmlkva(gf, ff, hf, psi, phi, theta, theta_prev):
    psi_prev = psi if gf in (EMPTY, FULL) else (psi - 1 if gf == UP else psi + 1)
    phi_prev = phi if ff in (EMPTY, FULL) else (phi - 1 if ff == UP else phi + 1)
    if min(psi, psi_prev, phi, phi_prev, theta, theta_prev) <= 0:
        return 0.0
    h, f, g = REPR_OP[hf], REPR_STATE[ff], REPR_STATE[gf]
    phase = -1.0 if ((f - 1) * (theta_prev - 1)) & 1 else 1.0
    w = ninej(h - 1, theta_prev - 1, theta - 1, f - 1, phi_prev - 1, phi - 1,
              g - 1, psi_prev - 1, psi - 1)
    return phase * matrix_el(gf, hf, ff) * sqrt(psi * phi_prev * theta) * w

def mults(steps):
    out, b = [], 1
    for s in steps:
        b += 1 if s == 1 else (-1 if s == 2 else 0)
        out.append(b)
    return out

def chain_product(bra, ket, ops):
    """prod_j L_j over all orbitals. ops: {orbital: (hf, theta_after)}."""
    pb, pk = mults(bra), mults(ket)
    theta, v = 1, 1.0
    for k in range(len(bra)):
        tp = theta
        hf, theta = ops.get(k, (OP_UNITY, theta))
        v *= hmlkva(bra[k] + 1, ket[k] + 1, hf, pb[k], pk[k], theta, tp)
    return v

# ------------------------------------------------------------ determinants
def csf_space(norb, nel, s2):
    """All step vectors with nel electrons and final 2S = s2."""
    out = []
    for st in itertools.product(range(4), repeat=norb):
        if sum((0, 1, 1, 2)[x] for x in st) != nel:
            continue
        b, ok = 0, True
        for x in st:
            b += 1 if x == 1 else (-1 if x == 2 else 0)
            if b < 0: ok = False; break
        if ok and b == s2:
            out.append(st)
    return out

def csf_vectors(norb, steps_list, ms2):
    drt = hexpr.Drt.from_csfset(np.array(steps_list, dtype=np.int32), norb=norb)
    vecs = []
    for i in range(len(steps_list)):
        al, be, co = drt.csf_to_dets(i, ms2)
        v = {}
        for a, b, c in zip(al[:, 0], be[:, 0], co):
            if c != 0.0:
                v[int(a) | (int(b) << norb)] = c
        vecs.append(v)
    return vecs

def ann(v, i):
    out = {}
    for d, c in v.items():
        if d >> i & 1:
            out[d ^ (1 << i)] = out.get(d ^ (1 << i), 0.0) + c * (-1) ** bin(d & ((1 << i) - 1)).count("1")
    return out

def cre(v, i):
    out = {}
    for d, c in v.items():
        if not d >> i & 1:
            out[d | (1 << i)] = out.get(d | (1 << i), 0.0) + c * (-1) ** bin(d & ((1 << i) - 1)).count("1")
    return out

def dot(u, v):
    return sum(c * v.get(d, 0.0) for d, c in u.items())

def sasaki_T(norb, v, p, q, k2, m2):
    """(a+_p a~_q)^k_m |v>, doubled k, m.  a~_{q,+1/2} = a_{q,beta},
    a~_{q,-1/2} = -a_{q,alpha}."""
    out = defaultdict(float)
    for mu in (1, -1):
        for nu in (1, -1):
            c = cg(1, mu, 1, nu, k2, m2)
            if c == 0.0:
                continue
            if nu == 1:
                w, sign = ann(v, norb + q), 1.0
            else:
                w, sign = ann(v, q), -1.0
            w = cre(w, p if mu == 1 else norb + p)
            for d, x in w.items():
                out[d] += c * sign * x
    return dict(out)

# ------------------------------------------------------------ operator chains
def chain_for(p, q, k2):
    """Sasaki chain (orbital -> (hf, theta)) for (a+_p a~_q)^k and the sign s with
    (a+_p a~_q)^k = s * chain.  theta in multiplicities."""
    th = k2 + 1
    if p == q:
        return {p: (OP_CAT if k2 == 2 else OP_CAS, th)}, 1.0
    if p > q:   # (a+_p a~_q)^k: q first (annihilator), then p
        return {q: (OP_A, 2), p: (OP_C, th)}, 1.0
    # p < q: chain is (a~_q a+_p)^k ; (a+_p a~_q)^k = -(-1)^(1-k) (a~_q a+_p)^k
    return {p: (OP_C, 2), q: (OP_A, th)}, -(-1) ** (1 - k2 // 2)

# ------------------------------------------------------------ the check
def run(norb, k2):
    worst_we, ratios = 0.0, defaultdict(set)
    for nel in range(1, 2 * norb):
        smax = min(nel, 2 * norb - nel)
        spaces = {s2: csf_space(norb, nel, s2) for s2 in range(smax % 2, smax + 1, 2)}
        spaces = {s: l for s, l in spaces.items() if l}
        vec = {}
        for s2, lst in spaces.items():
            for ms2 in range(-s2, s2 + 1, 2):
                vec[s2, ms2] = csf_vectors(norb, lst, ms2)
        for sk, kl in spaces.items():          # ket
            for sb, bl in spaces.items():      # bra
                if abs(sb - sk) > k2 or sb + sk < k2:
                    continue
                for ib, bra in enumerate(bl):
                    for ik, ket in enumerate(kl):
                        for p in range(norb):
                            for q in range(norb):
                                # Wigner-Eckart: X = (-1)^(S'-M') (S' k S; -M' m M) R
                                Rs = []
                                for mk in range(-sk, sk + 1, 2):
                                    for m in range(-k2, k2 + 1, 2):
                                        mb = mk + m
                                        if abs(mb) > sb:
                                            continue
                                        x = dot(vec[sb, mb][ib], sasaki_T(norb, vec[sk, mk][ik], p, q, k2, m))
                                        t = (-1) ** ((sb - mb) // 2) * threej(sb, -mb, k2, m, sk, mk)
                                        if abs(t) > 1e-12:
                                            Rs.append(x / t)
                                        elif abs(x) > 1e-12:
                                            worst_we = max(worst_we, abs(x))
                                R = Rs[0]
                                worst_we = max(worst_we, max(abs(r - R) for r in Rs))
                                ops, s = chain_for(p, q, k2)
                                c = s * chain_product(bra, ket, ops)
                                if abs(R) < 1e-12 and abs(c) < 1e-12:
                                    continue
                                if abs(c) < 1e-12 or abs(R) < 1e-12:
                                    ratios[sb, sk].add("MISMATCH zero")
                                    continue
                                ratios[sb, sk].add(float(round(R / c, 10)))
    print(f"norb={norb} rank={k2/2:g}: Wigner-Eckart consistency {worst_we:.1e}")
    for (sb, sk), r in sorted(ratios.items()):
        print(f"   2S'={sb} 2S={sk}:  R/prod(L) = {sorted(r, key=str)}")
    return bool(ratios) and worst_we < 1e-12 and all(
        isinstance(x, float) and abs(x - (-1) ** ((k2 + sb - sk) // 2) * sqrt(sk + 1)) < 1e-9
        for (sb, sk), r in ratios.items() for x in r)

if __name__ == "__main__":
    hexpr.init()
    # 9j spot checks from the v1 paper (Sec. 2.8): 1/2, -1/4, 1/2
    print("9j checks", ninej(1, 0, 1, 0, 0, 0, 1, 0, 1), ninej(0, 1, 1, 1, 0, 1, 1, 1, 0),
          ninej(1, 1, 0, 1, 0, 1, 0, 1, 1))
    # v1 worked example: <(u,d,f)| H1 |(f,u,d)>, coefficient of h31 = -1
    print("v1 example", -sqrt(2) * chain_product((1, 2, 3), (3, 1, 2), {0: (OP_A, 2), 2: (OP_C, 1)}))
    norb = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    ok = all([run(norb, 0), run(norb, 2)])
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
