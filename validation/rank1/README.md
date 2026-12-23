# validation/rank1

Checks of the rank-1 spin operators: the formulation behind
`hexpr_rank1_pair` in Python, and comparisons of both the formulation and the
C evaluator with determinants. The formulas are explained in
[docs/RANK1_OPERATORS.md](../../docs/RANK1_OPERATORS.md).

These are validation scripts, written for clarity and not for speed. They are
not part of the library or of its test suites (`make check` has
`c/tests/test_rank1.c`), and their functions are not an API.

## Running

They need Python 3.8 or later, NumPy and a built library (`make -C c`).

```sh
bash validation/rank1/run_all.sh      # about two minutes
```

Each check prints `PASS` or `FAIL` and exits with 0 or 1.

## The scripts

| script | what it checks | uses the C evaluator |
|---|---|---|
| `rank1_proto.py` | the product formula at rank 0 and 1 against determinants, every CSF pair and every M of 3 orbitals; defines the functions the others use | no |
| `rank1_extra.py` | adjoint relation and total spin of the formula, 4 orbitals | no |
| `rankk_check.py` | the normalisation at final rank 0, 1 and 2 for chains of up to four operators, against determinants; the closed 6j form of `L_j` on an orbital without an operator | no |
| `worked_examples.py` | worked examples factor by factor: formula, determinants and C | yes |
| `check_c_rank1.py` | the C evaluator against determinants (every pair up to 4 orbitals, random pairs of 6 and 8) and against the Python formula (every pair up to 5 orbitals) | yes |
| `ly_order_check.py` | the relabelling of external orbitals used by the Liu-Yoshimine symbolic matrices holds for the rank-1 elements | yes |

The determinants come from `hexpr_csf_to_dets` in every case. That function
is checked separately against PySCF ([../csf2det_vs_pyscf.py](../csf2det_vs_pyscf.py)).

## Correspondence with the C code

The C evaluator `c/src/csf/csf_rank1.c` was written from this formulation.

| Python (`rank1_proto.py`) | C |
|---|---|
| `hmlkva`, `MEL`, `REPR_OP`, `REPR_STATE` | `hmlkva`, `MATRIX_EL_TABLE` in `c/src/loopgen/expr_tree.c`, read through `hexpr_lk_value_direct` |
| `sixj`, `ninej` (sums over factorials) | `wigner_9j` in `c/wig/` |
| `mults` (`2S + 1` after each orbital) | `walk_spins` (`2S`) |
| `chain_for` (operators, ranks and sign for `(p, q)`) | the branches of `eval_pq` |
| `chain_product` (all orbitals) | the loop of `eval_pq` |

Differences, none of which changes a value:

- C starts at the lower of `p`, `q` and skips the orbitals where `L_j = 1`.
- C finds the possible `(p, q)` from the occupations; the scripts try all.
- C keeps the values of `L_j` in a table.
- `MEL` leaves out the three rows of the operator codes `ACS` and `ACT`,
  which these chains do not use.
