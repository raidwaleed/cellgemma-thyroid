#!/bin/sh
# Parallel ranged download of the pinned CellGemma revision (single-stream was ~2.6 MB/s on this host), then sha256 check.
set -e
R=6212145e0131d3744171739ea5232afc6aaa7c76; B=https://huggingface.co/google/cellgemma-e4b/resolve/$R; D=/root/weights; P=/root/parts
mkdir -p $D/decoders/tahoe $P; T0=$(date +%s)
for f in config.json generation_config.json tokenizer_config.json model.safetensors.index.json decoders/tahoe/mean_delta_global.json tokenizer.json controls_sample.json; do curl -sfL -o $D/$f $B/$f; done
CH=200000000
: > $P/jobs
while read f size sha; do case $f in model-*) n=$(( (size + CH - 1) / CH )); i=0; while [ $i -lt $n ]; do s=$((i*CH)); e=$((s+CH-1)); echo "$f $i $s $e" >> $P/jobs; i=$((i+1)); done;; esac; done < /root/st/files.txt
cat $P/jobs | xargs -P 24 -L 1 sh -c 'until curl -sfL --retry 5 -o /root/parts/$0.$(printf %04d $1) -r $2-$3 '$B'/$0; do sleep 1; done'
for f in model-00001-of-00003.safetensors model-00002-of-00003.safetensors model-00003-of-00003.safetensors; do cat $P/$f.* > $D/$f; rm -f $P/$f.*; done
T1=$(date +%s); echo DL_S=$((T1-T0))
cd $D; ok=1; while read f size sha; do [ -n "$sha" ] || continue; h=$(sha256sum $f | cut -c1-64); [ "$h" = "$sha" ] && echo "OK $f" || { echo "BAD $f"; ok=0; }; done < /root/st/files.txt
echo SHA_S=$(( $(date +%s)-T1 )) ALL_OK=$ok; du -sb $D; echo FETCH_DONE
