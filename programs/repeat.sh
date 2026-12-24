#!/bin/bash
# Repeats the whole decision from the stored records: every record is tested again, then the covering of both ranges, then two controls.
# About 15 minutes on one core.  Needs Python 3.12, numpy and python-flint 0.9.0.  Run it in the folder programs/.  Ends with an error if anything is open.
set -eo pipefail
W=${1:-work}; if [ -e "$W" ]; then echo "$W exists already: give another folder name"; exit 1; fi; mkdir -p "$W/small" "$W/large" "$W/minus"
(cd ../records && sha256sum -c SHA256SUMS)
python check5.py test
for part in small large; do
  gunzip -c "../records/closed_$part.jsonl.gz" > "$W/$part/closed_$part.jsonl"
  python -u check5.py certs "$W/$part" "$W/$part/valid_$part.jsonl" 7200          # exit code 1 if one record is refused or not reached
done
python check5.py cover 2 0 "$W/small" "$W/small"                                    # X1 <= 2, nothing left out
python check5.py cover 2:4 0.02 "$W/large" "$W/large"                               # 2 <= X1 <= 4; the zone 0.02 lies in the region of the theorem near the ray
python check5.py off 2 0 "$W/small" "$W/small"
python check5.py off 2:4 0.02 "$W/large" "$W/large"
# control: without the last valid record one box must be missing
sed '$d' "$W/small/valid_small.jsonl" > "$W/minus/valid_minus.jsonl"
python check5.py cover 2 0 "$W/small" "$W/minus" > "$W/minus.log" || true
cat "$W/minus.log"
grep -q 'NOT COMPLETE: 1 boxes missing' "$W/minus.log" || { echo "the control did not find the missing record"; exit 1; }
echo "RESULT ALL CHECKS PASSED"
