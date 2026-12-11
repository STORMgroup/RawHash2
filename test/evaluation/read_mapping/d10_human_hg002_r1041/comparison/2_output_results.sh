#!/bin/bash

echo "=== Audit Summary (eval_audit.py) ==="
cat "d10_human_hg002_r1041_rawhash2_r10large.audit"

echo
echo "=== Legacy pafstats / analyze_paf Summary ==="
echo "RawHash2 throughput (mean/median)"
grep "BP per sec:" "d10_human_hg002_r1041_rawhash2_r10large.throughput"
grep "RawHash2 Mean time per read" "d10_human_hg002_r1041_rawhash2_r10large.comparison"
grep "RawHash2 Mean # of sequenced bases per read" "d10_human_hg002_r1041_rawhash2_r10large.comparison"
grep "RawHash2 Mean # of sequenced chunks per read" "d10_human_hg002_r1041_rawhash2_r10large.comparison"
grep "RawHash2 precision:" "d10_human_hg002_r1041_rawhash2_r10large.comparison"
grep "RawHash2 recall:" "d10_human_hg002_r1041_rawhash2_r10large.comparison"
grep "RawHash2 F-1 score:" "d10_human_hg002_r1041_rawhash2_r10large.comparison"

echo
echo '(Indexing) Timing and memory usage results:'
for i in ../*/*index*.time; do
	[ -f "$i" ] || continue
	echo "$i"
	awk '{
		if(NR == 2){ time = $NF }
		else if(NR == 3){ time += $NF; printf("CPU Time: %.2f\n", time) }
		else if(NR == 10){ printf("Memory (GB): %.2f\n\n", $NF/1000000) }
	}' "$i"
done

echo '(Mapping) Timing and memory usage results:'
for i in ../*/*_map_*.time; do
	[ -f "$i" ] || continue
	echo "$i"
	awk '{
		if(NR == 2){ time = $NF }
		else if(NR == 3){ time += $NF; printf("CPU Time: %.2f\n", time) }
		else if(NR == 10){ printf("Memory (GB): %.2f\n\n", $NF/1000000) }
	}' "$i"
done
