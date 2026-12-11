#!/usr/bin/env bash
# Run ORBL over an input in chunks of 500 lines, one at a time (each ORF is one request to the Broad's CodAlignView
# server, so this stays serial). Finished chunks are skipped on a rerun; a failed chunk is retried up to 3 times.
# An ORF that ORBL itself rejects with an AssertionError (2026-12-08: pan_056902 lifts to 2 nt of hg38, "Fewer
# than 3 non-gap bases") is logged to OUTDIR/skipped.tsv and left out; the chunk goes on from the next line.
# summarize.py counts an ORF missing from orbl.tsv as not lifted.
#   bash code/conservation/orbl/run_orbl.sh ALNSET INPUT OUTDIR [orbl.py options]
#   e.g. bash code/conservation/orbl/run_orbl.sh mm39_35_placental results/conservation/orbl/inputs/mm39.in results/conservation/orbl/mm39 --components --extraFields pan_id,smorf_type,biotype
# Output: OUTDIR/chunks/*.out, then OUTDIR/orbl.tsv (all chunks, with ORBL's --header line once).
set -euo pipefail
ALNSET=$1 IN=$2 OUTDIR=$3; shift 3
ORBL=${ORBL_DIR:?set ORBL_DIR to the ORBL_tools folder}/orbl.py
TIMEOUT=${ORBL_TIMEOUT:-1800}   # s per orbl.py call; a chunk takes ~6.5 min. 2026-12-08: a server request hung 2 h
mkdir -p "$OUTDIR/chunks"
split -l 500 -d -a 3 "$IN" "$OUTDIR/chunks/in."
n=$(ls "$OUTDIR"/chunks/in.* | wc -l)
keep() {   # append ORBL's finished lines from $1 to $2 (the header only once)
    [[ -s $1 ]] || return 0
    if [[ -s $2 ]]; then tail -n +2 "$1" >> "$2"; else cat "$1" > "$2"; fi
}
for f in "$OUTDIR"/chunks/in.*; do
    out=${f/\/in./\/out.}
    [[ -s $out ]] && continue
    rest=$f try=0
    rm -f "$out.acc" "$out.tmp"; touch "$out.acc"
    while :; do
        if timeout "$TIMEOUT" python3 "$ORBL" "$ALNSET" "$rest" "$out.tmp" --header "$@" 2> "$out.err"; then
            keep "$out.tmp" "$out.acc"; break
        fi
        cat "$out.err"
        if grep -q "^AssertionError" "$out.err"; then
            k=0; [[ -s $out.tmp ]] && k=$(( $(wc -l < "$out.tmp") - 1 ))   # ORFs finished before the crash
            bad=$(sed -n "$((k + 1))p" "$rest")
            echo "$(date +%T) skipped (ORBL AssertionError): $bad"
            printf '%s\n' "$bad" >> "$OUTDIR/skipped.tsv"
            keep "$out.tmp" "$out.acc"
            tail -n +$((k + 2)) "$rest" > "$out.rest.new"; mv "$out.rest.new" "$out.rest"; rest=$out.rest
            [[ -s $rest ]] || break
            try=0; continue
        fi
        try=$((try + 1))
        echo "$(date +%T) $f failed (try $try; exit 124 = timed out)"
        (( try >= 3 )) && { echo "giving up on $f"; exit 1; }
        sleep 60
    done
    mv "$out.acc" "$out"; rm -f "$out.tmp" "$out.err" "$out.rest"
    echo "$(date +%T) $(ls "$OUTDIR"/chunks/out.[0-9][0-9][0-9] | wc -l)/$n chunks"
done
{ head -1 "$OUTDIR/chunks/out.000"; for f in "$OUTDIR"/chunks/out.[0-9][0-9][0-9]; do tail -n +2 "$f"; done; } > "$OUTDIR/orbl.tsv"
echo "done: $OUTDIR/orbl.tsv ($(($(wc -l < "$OUTDIR/orbl.tsv") - 1)) ORFs)"
