"""Per-orbital factors L_j of worked examples (docs/RANK1_OPERATORS.md, Sec. 4),
with their reduced matrix elements from the product, from determinants and from
the C evaluator. Exit status 0 = PASS."""
import sys, os
from math import sqrt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rank1_proto import (hmlkva, ninej, matrix_el, mults, REPR_OP, REPR_STATE,
                         OP_UNITY, OP_A, OP_C, OP_CAT, sasaki_T, csf_space,
                         csf_vectors, dot, threej)
import hexpr

NAME = "eudf"

def table(title, bra, ket, ops, k2, sb, sk):
    print(f"== {title}: bra {''.join(NAME[s] for s in bra)} (2S'={sb}), "
          f"ket {''.join(NAME[s] for s in ket)} (2S={sk})")
    pb, pk = mults(bra), mults(ket)
    theta, prod = 1, 1.0
    print(" k  h      theta  [Phi_k] [Psi_k]  phase  sqrt(...)   9j          <g~hf>     L_k")
    for k in range(len(bra)):
        tp = theta
        hf, theta = ops.get(k, (OP_UNITY, theta))
        g, f = bra[k] + 1, ket[k] + 1
        psi, phi = pb[k], pk[k]
        psi0 = psi if g in (1, 4) else (psi - 1 if g == 2 else psi + 1)
        phi0 = phi if f in (1, 4) else (phi - 1 if f == 2 else phi + 1)
        h, ff, gg = REPR_OP[hf], REPR_STATE[f], REPR_STATE[g]
        ph = -1 if ((ff - 1) * (tp - 1)) & 1 else 1
        w = ninej(h - 1, tp - 1, theta - 1, ff - 1, phi0 - 1, phi - 1, gg - 1, psi0 - 1, psi - 1)
        mel = matrix_el(g, hf, f)
        L = hmlkva(g, f, hf, psi, phi, theta, tp)
        prod *= L
        print(f" {k+1}  {hf:2d}  {(theta-1)/2:5.1f}  {phi:5d}  {psi:6d}   {ph:+d}  "
              f"{sqrt(psi*phi0*theta):9.6f}  {w:+.6f}  {mel:+.6f}  {L:+.6f}"
              f"   (9j args h,th',th / f,phi',phi / g,psi',psi = "
              f"{(h-1)/2},{(tp-1)/2},{(theta-1)/2} / {(ff-1)/2},{(phi0-1)/2},{(phi-1)/2} / "
              f"{(gg-1)/2},{(psi0-1)/2},{(psi-1)/2})")
    R = (-1) ** ((k2 + sb - sk) // 2) * sqrt(sk + 1) * prod
    print(f"  prod L = {prod:+.10f},  R = {R:+.10f}")
    return R

def det_R(norb, bra, ket, p, q, sb, sk):
    """Reduced element from determinants (Edmonds), via M'=M+m with a nonzero 3j."""
    vb = {ms: csf_vectors(norb, [bra], ms)[0] for ms in range(-sb, sb + 1, 2)}
    vk = {ms: csf_vectors(norb, [ket], ms)[0] for ms in range(-sk, sk + 1, 2)}
    for mk in vk:
        for m in (-2, 0, 2):
            mb = mk + m
            if mb in vb:
                t = (-1) ** ((sb - mb) // 2) * threej(sb, -mb, 2, m, sk, mk)
                if abs(t) > 1e-12:
                    return dot(vb[mb], sasaki_T(norb, vk[mk], p, q, 2, m)) / t

def compare(R, norb, bra, ket, p, q, sb, sk):
    """R from the product against determinants and hexpr.rank1_pair."""
    d = det_R(norb, bra, ket, p, q, sb, sk)
    c = {(int(a), int(b)): float(x) for a, b, x in zip(*hexpr.rank1_pair(bra, ket))}.get((p, q), 0.0)
    print(f"  determinants: {d:+.10f},  C: {c:+.10f}")
    return max(abs(R - d), abs(R - c)) < 1e-12

ok = True
hexpr.init()
# Example A: the bra of the v1 example, ket now a triplet; (a+_3 a~_1)^1
bra, ket = (1, 2, 3), (3, 1, 1)
R = table("A  (a+_3 a~_1)^1", bra, ket, {0: (OP_A, 2), 2: (OP_C, 3)}, 2, 0, 2)
ok &= compare(R, 3, bra, ket, 2, 0, 0, 2)
# Example B: spin density on the lower orbital; orbital 2 is a tail orbital
bra, ket = (1, 2), (1, 1)
R = table("B  [a+_1 a~_1]^1", bra, ket, {0: (OP_CAT, 3)}, 2, 0, 2)
ok &= compare(R, 2, bra, ket, 0, 0, 0, 2)
R = table("B' [a+_2 a~_2]^1", bra, ket, {1: (OP_CAT, 3)}, 2, 0, 2)
ok &= compare(R, 2, bra, ket, 1, 1, 0, 2)
# Example C: identical steps above the operator, yet L != 1 (the tail)
bra, ket = (1, 1, 1), (1, 2, 1)
R = table("C  [a+_1 a~_1]^1", bra, ket, {0: (OP_CAT, 3)}, 2, 3, 1)
ok &= compare(R, 3, bra, ket, 0, 0, 3, 1)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
