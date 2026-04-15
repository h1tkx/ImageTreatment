#!/bin/bash
# Script de calcul du squelette par amincissements successifs et iteratifs
# Usage: ./skeleton.sh <image_binaire.pbm> <squelette_resultat.pbm>

if [ $# -ne 2 ]; then
  echo "Usage: $0 <image_binaire.pbm> <squelette_resultat.pbm>"
  exit 1
fi

INPUT="$1"
OUTPUT="$2"

PREV=$(mktemp /tmp/skel_prev_XXXXXX.pbm)
CURR=$(mktemp /tmp/skel_curr_XXXXXX.pbm)

cp "$INPUT" "$PREV"

CHANGED=1
while [ $CHANGED -eq 1 ]; do
  cp "$PREV" "$CURR"
  # Appliquer les 8 elements structurants en sequence
  for k in 1 2 3 4 5 6 7 8; do
    ./thinning "$CURR" "b${k}.mx" "$CURR"
  done
  # Verifier si l'image a change
  RESULT=$(./comparison "$PREV" "$CURR" 2>&1)
  if echo "$RESULT" | grep -q "identiques"; then
    CHANGED=0
  else
    cp "$CURR" "$PREV"
  fi
done

cp "$CURR" "$OUTPUT"
rm -f "$PREV" "$CURR"
echo "Squelette calcule dans $OUTPUT"
