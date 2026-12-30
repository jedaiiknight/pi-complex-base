#!/bin/bash
# A checked pair of runs, at position P and at P + 13, that can be stopped and started again.
#
#     bash runpair.sh P THREADS TABLE
#
# Run it in a folder that holds gpp2.c, kgen_pow.h, gfar.py, gcompare.py and certified_reader.py. It computes
# the first run (a.state), then the second (b.state, cut into the same pieces), then compares them (cmp.txt)
# and reads the digits (digits.txt). Started again after an interruption, it goes on at the first piece that
# is not in the state files. Progress goes to pair.log. Only one copy runs at a time: a running copy touches
# the file 'heartbeat' once a minute, and a new copy leaves if that file is fresh.
# To stop after the piece in hand: touch a.state.stop (or b.state.stop); remove the file before starting again.
cd "$(dirname "$0")" || exit 1
P=$1; TH=$2; F=$3
[ -n "$P" ] && [ -n "$TH" ] && [ -f "$F" ] || { echo "usage: bash runpair.sh P THREADS TABLE"; exit 2; }
Q=$((P + 13)); L=pair.log
if [ -f heartbeat ] && [ $(( $(date +%s) - $(stat -c %Y heartbeat) )) -lt 150 ]; then echo "another copy is running (the heartbeat file is fresh)"; exit 0; fi
( while kill -0 $$ 2>/dev/null; do touch heartbeat; sleep 60; done ) &       # ends within a minute of this script's end
HB=$!
trap 'kill $HB 2>/dev/null' EXIT
log(){ echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> $L; }
count(){ if [ -f "$1" ]; then grep -c . "$1"; else echo 0; fi; }
log "started: positions $P and $Q, $TH threads; pieces already done: $(count a.state) and $(count b.state)"
for r in a b; do
  if [ $r = a ]; then pos=$P; like=""; else pos=$Q; like="--like $P"; fi
  if [ ! -f $r.done ]; then
    t0=$(date +%s)
    GPP_SFDEEP="$F" python3 gfar.py $pos $like --threads $TH --state $r.state --sums-only >> job$r.log 2>&1
    rc=$?
    if [ $rc -ne 0 ]; then log "run $r (position $pos) stopped with exit code $rc after $(( $(date +%s) - t0 )) s of this session: $(tail -n 1 job$r.log | cut -c1-300)"; exit 1; fi
    awk -v r=$r -v p=$pos '{t += $14; c += $16; n += $12} END {printf "run %s (position %s) complete: %d pieces, %.0f s inside the program, %d prime powers, %d checks on the way, build %s\n", r, p, NR, t, n, c, $15}' $r.state > $r.done
    log "$(cat $r.done)"
  fi
done
python3 gcompare.py $P a.state $Q b.state > cmp.txt 2>&1
rc=$?
log "the two runs against each other (gcompare.py, exit code $rc): $(grep "^cofactor sums\|^RESULT" cmp.txt | tr '\n' ' ')"
GPP_SFDEEP="$F" python3 gfar.py $P --threads $TH --state a.state > digits.txt 2>&1
log "digits read (digits.txt). DONE"
