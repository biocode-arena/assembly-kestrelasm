#!/bin/bash
# KestrelAsm entry point:  run.sh <manifest.tsv> <out.fa> <threads>
set -euo pipefail
if [ $# -lt 2 ]; then
  echo "usage: run.sh <manifest.tsv> <out.fa> [threads]" >&2
  exit 1
fi
MANIFEST=$1
OUT=$2
THREADS=${3:-8}
DIR=$(cd "$(dirname "$0")" && pwd)
MDIR=$(cd "$(dirname "$MANIFEST")" && pwd)
BIN="$DIR/bin/kestrel"
if [ ! -x "$BIN" ]; then
  bash "$DIR/build.sh" >&2
fi

SR=()
LR=()
LRTECH=""
first=1
while IFS=$'\t' read -r sample tech files rest || [ -n "${sample:-}" ]; do
  if [ $first -eq 1 ]; then first=0; continue; fi   # header
  [ -z "${sample:-}" ] && continue
  tech=$(echo "$tech" | tr 'A-Z' 'a-z' | tr -d '[:space:]')
  files=$(echo "$files" | tr -d '\r')
  IFS=',' read -r -a arr <<< "$files"
  for f in "${arr[@]}"; do
    f=$(echo "$f" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
    [ -z "$f" ] && continue
    case "$f" in
      /*) p="$f" ;;
      *) p="$MDIR/$f" ;;
    esac
    case "$tech" in
      ont|nanopore|hifi|pacbio|clr) LR+=("$p"); LRTECH=$tech ;;
      *) SR+=("$p") ;;
    esac
  done
done < "$MANIFEST"

OUTDIR=$(dirname "$OUT")
mkdir -p "$OUTDIR"
if [ ${#LR[@]} -gt 0 ]; then
  "$BIN" lr "$OUT" "$THREADS" "${LR[@]}"
elif [ ${#SR[@]} -gt 0 ]; then
  "$BIN" sr "$OUT" "$THREADS" "${SR[@]}"
else
  echo "no input files in manifest" >&2
  exit 1
fi
