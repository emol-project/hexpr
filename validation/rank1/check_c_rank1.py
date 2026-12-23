"""Check the C evaluator hexpr_rank1_pair (via hexpr.rank1_pair).

 (A) against determinants, built with hexpr's own csf2det: every CSF pair and
     every (p, q) for norb <= NDET, plus random pairs for larger norb;
 (B) against the Python prototype formula (rank1_proto.chain_product) for every
     pair and (p, q) up to norb = NPROTO;
 (C) the identities sum_p R(I,I,p,p) = -sqrt2 sqrt(S(S+1)(2S+1)) and
     R_qp(ket,bra) = (-1)^(S'-S) R_pq(bra,ket).
Usage: python check_c_rank1.py [NDET] [NPROTO]
"""
import sys, os, random, itertools
from math import sqrt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rank1_proto import (csf_space, csf_vectors, sasaki_T, dot, threej,
                         chain_for, chain_product)
import hexpr

NDET = int(sys.argv[1]) if len(sys.argv) > 1 else 4
NPROTO = int(sys.argv[2]) if len(sys.argv) > 2 else 5
TOL = 1e-12


def c_terms(bra, ket):
    p, q, r = hexpr.rank1_pair(bra, ket)
    return {(int(a), int(b)): float(c) for a, b, c in zip(p, q, r)}


def proto_R(bra, ket, p, q, sb, sk):
    ops, s = chain_for(p, q, 2)
    return (-1) ** (1 + (sb - sk) // 2) * sqrt(sk + 1) * s * chain_product(bra, ket, ops)


def spaces(norb):
    for nel in range(1, 2 * norb):
        smax = min(nel, 2 * norb - nel)
        sp = {s: l for s in range(smax % 2, smax + 1, 2) if (l := csf_space(norb, nel, s))}
        yield nel, sp


def det_R_all(norb, bra, ket, sb, sk, vb, vk):
    """R_pq for all p, q from determinants (one nonzero 3j per pair)."""
    for mk in range(-sk, sk + 1, 2):
        for m in (-2, 0, 2):
            mb = mk + m
            if abs(mb) > sb:
                continue
            t = (-1) ** ((sb - mb) // 2) * threej(sb, -mb, 2, m, sk, mk)
            if abs(t) > 1e-12:
                out = {}
                for p in range(norb):
                    for q in range(norb):
                        x = dot(vb[mb], sasaki_T(norb, vk[mk], p, q, 2, m))
                        if abs(x) > 1e-14:
                            out[p, q] = x / t
                return out
    return {}


def check_det_full(norb):
    worst, npairs, nterms = 0.0, 0, 0
    for nel, sp in spaces(norb):
        vec = {}
        for s2, lst in sp.items():
            for ms2 in range(-s2, s2 + 1, 2):
                vec[s2, ms2] = csf_vectors(norb, lst, ms2)
        for sb, bl in sp.items():
            for sk, kl in sp.items():
                if abs(sb - sk) > 2:
                    continue
                for ib, bra in enumerate(bl):
                    vb = {ms: vec[sb, ms][ib] for ms in range(-sb, sb + 1, 2)}
                    for ik, ket in enumerate(kl):
                        vk = {ms: vec[sk, ms][ik] for ms in range(-sk, sk + 1, 2)}
                        d = det_R_all(norb, bra, ket, sb, sk, vb, vk) if sb + sk >= 2 else {}
                        c = c_terms(bra, ket)
                        for key in set(d) | set(c):
                            worst = max(worst, abs(d.get(key, 0.0) - c.get(key, 0.0)))
                        npairs += 1
                        nterms += len(c)
    return worst, npairs, nterms


def check_det_random(norb, nsample, seed=1):
    rnd = random.Random(seed)
    worst, n = 0.0, 0
    for _ in range(nsample):
        nel = rnd.randrange(2, 2 * norb - 1)
        smax = min(nel, 2 * norb - nel)
        s_choices = [s for s in range(smax % 2, smax + 1, 2)]
        sk = rnd.choice(s_choices)
        sb = rnd.choice([s for s in s_choices if abs(s - sk) <= 2])
        if sb + sk < 2:
            continue
        lk, lb = csf_space(norb, nel, sk), csf_space(norb, nel, sb)
        ket = rnd.choice(lk)
        # bra: same occupation or one electron moved, so the pair is non-trivial
        cand = [b for b in lb if sum(abs((0, 1, 1, 2)[x] - (0, 1, 1, 2)[y])
                                     for x, y in zip(b, ket)) <= 2]
        if not cand:
            continue
        bra = rnd.choice(cand)
        vb = {ms: csf_vectors(norb, [bra], ms)[0] for ms in range(-sb, sb + 1, 2)}
        vk = {ms: csf_vectors(norb, [ket], ms)[0] for ms in range(-sk, sk + 1, 2)}
        d = det_R_all(norb, bra, ket, sb, sk, vb, vk)
        c = c_terms(bra, ket)
        for key in set(d) | set(c):
            worst = max(worst, abs(d.get(key, 0.0) - c.get(key, 0.0)))
        n += 1
    return worst, n


def check_proto_and_identities(norb):
    worst_p, worst_spin, worst_adj, n = 0.0, 0.0, 0.0, 0
    for nel, sp in spaces(norb):
        for sb, bl in sp.items():
            for sk, kl in sp.items():
                if abs(sb - sk) > 2:
                    continue
                for bra in bl:
                    for ket in kl:
                        c = c_terms(bra, ket)
                        rev = c_terms(ket, bra)
                        for p in range(norb):
                            for q in range(norb):
                                ref = proto_R(bra, ket, p, q, sb, sk) if sb + sk >= 2 else 0.0
                                worst_p = max(worst_p, abs(ref - c.get((p, q), 0.0)))
                                adj = (-1) ** ((sb - sk) // 2) * c.get((p, q), 0.0)
                                worst_adj = max(worst_adj, abs(rev.get((q, p), 0.0) - adj))
                        n += 1
                        if bra == ket and sk:
                            s = sk / 2
                            tot = sum(v for (p, q), v in c.items() if p == q)
                            worst_spin = max(worst_spin, abs(tot + sqrt(2) * sqrt(s * (s + 1) * (2 * s + 1))))
    return worst_p, worst_spin, worst_adj, n


if __name__ == "__main__":
    hexpr.init()
    ok = True
    for norb in range(2, NDET + 1):
        w, npairs, nt = check_det_full(norb)
        print(f"(A) determinants, norb={norb}: all {npairs} pairs x all (p,q), "
              f"{nt} terms, max|C - det| = {w:.1e}")
        ok &= w < TOL
    for norb, ns in ((6, 400), (8, 150)):
        w, n = check_det_random(norb, ns)
        print(f"(A) determinants, norb={norb}: {n} random pairs, max|C - det| = {w:.1e}")
        ok &= w < TOL
    for norb in range(2, NPROTO + 1):
        wp, ws, wa, n = check_proto_and_identities(norb)
        print(f"(B,C) norb={norb}: {n} pairs; max|C - proto| = {wp:.1e}, "
              f"total spin {ws:.1e}, adjoint {wa:.1e}")
        ok &= max(wp, ws, wa) < TOL
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
