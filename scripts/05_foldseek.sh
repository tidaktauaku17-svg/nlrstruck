#!/usr/bin/env bash
foldseek easy-search data/structures_nbarc_filtered data/structures_nbarc_filtered \
  foldseek/nbarc_allvsall.tsv tmp \
  --alignment-type 1 --exhaustive-search 1 -e 10 --max-seqs 10000 \
  --format-output "query,target,alntmscore,qtmscore,ttmscore,lddt,fident,evalue,alnlen"
