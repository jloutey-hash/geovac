#!/bin/sh
# sequential: one heavy process at a time; stop at the first case that does not pass
cd /c/Users/jlout/Desktop/Project_Geometric || exit 1
for c in "$@"; do
  python debug/pachucki_ext_denoms.py "$c" > "debug/data/pachucki_ext_denoms_$c.log" 2>&1
  rc=$?
  echo "$c exit $rc $(date +%H:%M:%S)" >> debug/data/pachucki_ext_denoms_run.status
  if [ $rc -ne 0 ]; then break; fi
done
