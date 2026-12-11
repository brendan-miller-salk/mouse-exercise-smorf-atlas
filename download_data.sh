#!/usr/bin/env bash
# Fetch the result files that are too large for GitHub from the Zenodo data bundle and place them where the
# scripts expect them (results/DATA_MANIFEST.tsv lists every file, its part, size, md5 and what needs it).
#
#   ./download_data.sh                 list the parts and what needs them
#   ./download_data.sh catalog         fetch one or more parts (names from the list)
#   ./download_data.sh --all           fetch everything (about 1 GB to download, 3.1 GB unpacked)
#   ./download_data.sh --verify        md5-check whatever is already on disk
#
# ZENODO_RECORD can override the record id (a newer version of the bundle).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
RECORD=${ZENODO_RECORD:-25070346}
MANIFEST=results/DATA_MANIFEST.tsv
BASE="https://zenodo.org/records/$RECORD/files"

md5_of() { if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }

parts() { awk -F'\t' 'NR>1 {print $1}' "$MANIFEST" | sort -u; }

list() {
    echo "Zenodo record: $RECORD"
    printf '%-22s %8s  %s\n' part size needed_by
    for p in $(parts); do
        awk -F'\t' -v p="$p" 'NR>1 && $1==p {b+=$3; n[$5]=1} END {
            s=""; for (k in n) s=s (s?", ":"") k; printf "%-22s %7.1fG  %s\n", p, b/1e9, s}' "$MANIFEST"
    done
    echo; echo "./download_data.sh <part> [<part> ...]   or   ./download_data.sh --all"
}

verify() {
    local bad=0 n=0
    while IFS=$'\t' read -r part path bytes md5 needed; do
        [[ $part == part ]] && continue
        [[ -f $path ]] || continue
        n=$((n + 1))
        if [[ $(md5_of "$path") != "$md5" ]]; then echo "MD5 MISMATCH: $path"; bad=$((bad + 1)); fi
    done < "$MANIFEST"
    echo "$n files on disk checked, $bad mismatches"
    [[ $bad -eq 0 ]]
}

fetch() {
    local p=$1
    awk -F'\t' -v p="$p" 'NR>1 && $1==p {f=1} END {exit !f}' "$MANIFEST" || { echo "unknown part: $p (see ./download_data.sh)" >&2; exit 1; }
    echo "== $p"
    curl -L --fail --retry 5 -o "$p.tar.gz" "$BASE/$p.tar.gz?download=1"
    tar -xzf "$p.tar.gz" && rm "$p.tar.gz"
    local bad=0
    while IFS=$'\t' read -r part path bytes md5 needed; do
        [[ $part == "$p" ]] || continue
        [[ -f $path ]] || { echo "missing after extraction: $path"; bad=$((bad + 1)); continue; }
        [[ $(md5_of "$path") == "$md5" ]] || { echo "MD5 MISMATCH: $path"; bad=$((bad + 1)); }
    done < "$MANIFEST"
    [[ $bad -eq 0 ]] && echo "   ok" || { echo "   $bad problems" >&2; exit 1; }
}

case ${1:-} in
    "") list ;;
    --verify) verify ;;
    --all) for p in $(parts); do fetch "$p"; done ;;
    *) for p in "$@"; do fetch "$p"; done ;;
esac
