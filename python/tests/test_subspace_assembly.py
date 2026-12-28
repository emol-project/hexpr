"""Assembly of H from csf_subspace_eval.

The subspace call evaluates every ordered pair (I, J), so a term may be
returned for (I, J), for (J, I), or for both.  In both orientations it has the
same (ij, pqrs) and the same coefficient, and it counts once
(docs/PAIR_API_SEMANTICS.md).  The integrals used here have only the
permutation symmetry of real orbitals: with the integrals of H2 every term
that is returned twice is multiplied by an integral that vanishes by symmetry,
which hides an assembly that counts it twice.
"""
import contextlib
import io
from pathlib import Path

import numpy as np
import pytest

import hexpr

EXAMPLE = (Path(__file__).parent.parent.parent
           / "example_ci" / "h2_3csfs" / "run.py")
CSFS = np.array([[3, 0], [0, 3], [1, 2]], dtype=np.uint8)


def _integrals(seed):
    rng = np.random.default_rng(seed)
    h = rng.normal(size=(2, 2))
    g = rng.normal(size=(2, 2, 2, 2))
    g = g + g.transpose(1, 0, 2, 3)
    g = g + g.transpose(0, 1, 3, 2)
    return h + h.T, g + g.transpose(2, 3, 0, 1)


def _exact(h, g):
    """H of the three two-electron singlets from products of orbitals."""
    d = [(0, 0), (0, 1), (1, 0), (1, 1)]          # (alpha, beta) orbitals
    H = np.array([[g[a, c, b, e] + h[a, c] * (b == e) + h[b, e] * (a == c)
                   for c, e in d] for a, b in d])
    r = np.sqrt(0.5)
    C = np.array([[1, 0, 0, 0], [0, 0, 0, 1], [0, r, r, 0]])
    return C @ H @ C.T


def _packed(h, g):
    pairs = [(0, 0), (1, 0), (1, 1)]
    return np.array([h[p] for p in pairs]
                    + [g[pairs[a] + pairs[b]]
                       for a in range(3) for b in range(a + 1)])


def test_terms_of_both_orientations_agree():
    ij, pqrs, coef, bra, ket = hexpr.csf_subspace_eval(CSFS, which="full")
    seen, repeated = {}, 0
    for k in range(len(ij)):
        key = (int(ij[k]), int(pqrs[k]))
        pair = {int(bra[k]), int(ket[k])}
        if key in seen:
            repeated += 1
            assert seen[key][0] == pair
            assert seen[key][1] == pytest.approx(coef[k], abs=1e-14)
        seen[key] = (pair, coef[k])
    assert repeated > 0


@pytest.mark.parametrize("seed", range(5))
def test_assembly_matches_determinants(seed):
    h, g = _integrals(seed)
    _, pqrs, coef, bra, ket = hexpr.csf_subspace_eval(CSFS, which="full")
    c = np.zeros((3, 3, 9))
    c[bra, ket, pqrs] = coef
    c[ket, bra, pqrs] = coef
    # The sign of a CSF is a convention; compare what does not depend on it.
    H, X = c @ _packed(h, g), _exact(h, g)
    np.testing.assert_allclose(np.abs(H), np.abs(X), atol=1e-12)
    np.testing.assert_allclose(np.linalg.eigvalsh(H), np.linalg.eigvalsh(X),
                               atol=1e-12)


@pytest.mark.parametrize("seed", range(5))
def test_h2_example_with_general_integrals(seed):
    """Run example_ci/h2_3csfs/run.py with its integrals replaced."""
    if not EXAMPLE.is_file():
        pytest.skip(f"{EXAMPLE} not present")
    h, g = _integrals(seed)
    mark = "# CSF set: three singlet"
    src = EXAMPLE.read_text(encoding="utf-8")
    assert src.count(mark) == 1
    env = {"_h": h, "_g": g, "__name__": "example"}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src.replace(mark, "h1eff, eri_act = _h, _g\n" + mark),
                     str(EXAMPLE), "exec"), env)
    np.testing.assert_allclose(np.linalg.eigvalsh(env["H"]),
                               np.linalg.eigvalsh(_exact(h, g)), atol=1e-12)
