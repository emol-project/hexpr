"""The Liu-Yoshimine relabelling is valid for the rank-1 operators.

In a CI program with symbolic matrices (Liu and Yoshimine) a matrix collects every member pair obtained by assigning
external orbitals to the labels of a sharing pattern, keeping the slots of
each CSF increasing. Labels used only by the bra and labels used only by the
ket may therefore appear in either order. For H this does not change the
coefficients. Here, for the rank-1 reduced elements R_pq, every member of
every sharing pattern (external patterns of up to two slots per CSF, S and S'
up to 3/2) is compared with its representative after relabelling p and q.
Reports the largest difference, and whether any difference is a pure sign.
The elements are those of the C evaluator (hexpr.rank1_pair).
Exit status 0 = PASS.
"""
import sys, os, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import numpy as np
import hexpr

hexpr.init()
OCC = (0, 1, 1, 2)
N_INT, N_EXT = 3, 4


def walks(n, nel):
    for st in itertools.product(range(4), repeat=n):
        if sum(OCC[x] for x in st) == nel:
            yield st


def valid(steps):
    b = 0
    for x in steps:
        b += {1: 1, 2: -1}.get(x, 0)
        if b < 0:
            return False
    return True


def R(bra, ket):
    p, q, r = hexpr.rank1_pair(np.array(bra, np.uint8), np.array(ket, np.uint8))
    return {(int(a), int(b)): float(c) for a, b, c in zip(p, q, r)}


def spin(steps):
    return sum({1: 1, 2: -1}.get(x, 0) for x in steps)


def place(internal, pattern, asn):
    s = list(internal) + [0] * N_EXT
    for code, a in zip(pattern, asn):
        s[N_INT + a] = code
    return tuple(s)


patterns = [(), (1,), (3,), (1, 1), (1, 2), (3, 1), (1, 3)]
worst, nmat, nmemb, sign_only, bad = 0.0, 0, 0, 0, []
for nel_int in range(1, 2 * N_INT + 1):
    ints = [w for w in walks(N_INT, nel_int)]
    for xi, xp, yi, yp in itertools.product(ints, patterns, ints, patterns):
        ne_x = sum(OCC[c] for c in xp)
        ne_y = sum(OCC[c] for c in yp)
        if nel_int + ne_x != sum(OCC[c] for c in yi) + ne_y:
            continue
        nb, nk = len(xp), len(yp)
        # sharing patterns: label lists, shared label = same orbital
        labs = range(nb + nk)
        seen = set()
        for kl in itertools.product(list(range(nb)) + [None] * 1, repeat=nk):
            used = [k for k in kl if k is not None]
            if len(set(used)) != len(used):
                continue
            ket_labels = [k if k is not None else nb + i for i, k in enumerate(kl)]
            key = tuple(ket_labels)
            if key in seen:
                continue
            seen.add(key)
            nlab = len(set(list(range(nb)) + ket_labels))
            members = []
            for orbs in itertools.permutations(range(N_EXT), nlab):
                lab2orb = dict(zip(sorted(set(list(range(nb)) + ket_labels)), orbs))
                ba = [lab2orb[i] for i in range(nb)]
                ka = [lab2orb[l] for l in ket_labels]
                if ba != sorted(ba) or ka != sorted(ka):
                    continue
                bra, ket = place(xi, xp, ba), place(yi, yp, ka)
                if not (valid(bra) and valid(ket)):
                    break
                if abs(spin(bra) - spin(ket)) > 2 or spin(bra) + spin(ket) < 2:
                    break
                members.append((bra, ket, {i: N_INT + lab2orb[l] for l, i in
                                           zip(sorted(lab2orb), range(len(lab2orb)))}, lab2orb))
            if len(members) < 2:
                continue
            rb, rk, _, rmap = members[0]
            rep = R(rb, rk)
            if not rep:
                continue
            nmat += 1
            inv = {N_INT + o: l for l, o in rmap.items()}
            for bra, ket, _, lab2orb in members[1:]:
                nmemb += 1
                mapped = {}
                for (p, q), v in rep.items():
                    pp = p if p < N_INT else N_INT + lab2orb[inv[p]]
                    qq = q if q < N_INT else N_INT + lab2orb[inv[q]]
                    mapped[pp, qq] = v
                got = R(bra, ket)
                for key2 in set(mapped) | set(got):
                    d = abs(mapped.get(key2, 0.0) - got.get(key2, 0.0))
                    if d > 1e-12:
                        if abs(mapped.get(key2, 0.0) + got.get(key2, 0.0)) < 1e-12:
                            sign_only += 1
                        if len(bad) < 5:
                            bad.append((rb, rk, bra, ket, key2, mapped.get(key2), got.get(key2)))
                    worst = max(worst, d)
print(f"symbolic matrices {nmat}, other members {nmemb}: max |R(member) - relabelled R(rep)| = {worst:.2e}")
print(f"differences that are a pure sign flip: {sign_only}")
for b in bad:
    print("  rep", b[0], b[1], " member", b[2], b[3], " (p,q)", b[4], " relabelled", b[5], " actual", b[6])
ok = nmemb > 0 and worst < 1e-12
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
