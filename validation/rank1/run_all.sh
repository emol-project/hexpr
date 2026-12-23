#!/bin/bash
# Run every check of this directory; exit status 0 if all pass.
#   PYTHON=python3 bash validation/rank1/run_all.sh
cd "$(dirname "$0")" || exit 1
fail=0
for s in rank1_proto rank1_extra rankk_check worked_examples check_c_rank1 ly_order_check; do
  echo "=== $s"
  "${PYTHON:-python3}" "$s.py" || { fail=$((fail + 1)); echo "$s: FAILED"; }
done
[ $fail -eq 0 ] && echo "rank-1 validation: ALL PASSED" || echo "rank-1 validation: $fail FAILED"
exit $((fail > 0))
