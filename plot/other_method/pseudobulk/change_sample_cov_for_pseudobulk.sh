#!/bin/bash
cd /node1/liuxy/MediCell/method_compare/TWAS/usefile/pseudobulk/cov/

for f in transposed_*_cov.tsv; do
  newfile="${f%.tsv}_2.tsv"
  echo "Processing: $f -> $newfile"
  
  awk 'NR==1 {
      printf "sampleid";
      for(i=2;i<=NF;i++) printf "\tX%s", $i;
      print ""
  }
  NR>1 {print}' "$f" > "$newfile"
done
