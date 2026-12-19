#!/bin/bash
for s in $(cat list_assemblies_shortid); do
  n=$(echo "$s" | cut -d"." -f1,2)
  mkdir -p "dante/$n"
  echo "=== $n $(date) ==="
  dante -q "$s" -o "dante/$n/$n.dante.gff3" -D Viridiplantae_v4.0 -dir "dante/$n" -c 16 2>&1 | tee "dante/$n/$n.log"
done
