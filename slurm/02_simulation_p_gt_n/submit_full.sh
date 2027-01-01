#!/bin/bash
# ---- CLUSTER-SPECIFIC settings: edit for your system ----
WORK=${WORK:-$HOME/complete-pca-work}            # work directory (data, runs, results)
NODE1=${NODE1:-node1}; NODE2=${NODE2:-node2}     # the two nodes used (timed runs alone on NODE1)
PART=${PART:-batch}; PART_HIGHMEM=${PART_HIGHMEM:-highmem}   # partitions (NODE1 is in the high-memory partition)
Z=${Z:-}                                          # dependency for the first job of the NODE2 lanes (was: other jobs on NODE2)
# -----------------------------------------------------------
# Table 2: submit the full runs (p = 500, 1,000, 1,500, 2,000; 5,000 iterations, 3 replicates). Lines for a p value that
# is not in the paper were removed. The p = 2,000 original-feature runs were cancelled and submitted again later by
# submit_more_p.sh.
#   timed : replicate 1 (seed 1), 8 runs, one after the other, each ALONE on <node1> (--exclusive)
#   acc   : replicates 2-3 (seeds 2, 3), 16 runs, accuracy only (times never reported)
#           <node2> lanes 1-2 after other jobs on <node2> end (memory); lane 3 (13 GiB runs) at once
# Every lane is an afterany chain, so the order is fixed. Job ids go to ../logs/jobs_full.csv.
# Usage (on the cluster): cd $WORK/p_gt_n/code && bash submit_full.sh
set -uo pipefail
cd $WORK/p_gt_n/code
LOG=../logs/jobs_full.csv
echo "jobid,name,p,seed,rep,role,node,mem,dependency" > $LOG
sub() { # name p seed rep role node mem dependency [extra sbatch options]
  local name=$1 p=$2 seed=$3 rep=$4 role=$5 node=$6 mem=$7 dep=$8; shift 8
  local part=$PART; [ $node = $NODE1 ] && part=$PART_HIGHMEM
  local d=""; [ -n "$dep" ] && d="--dependency=$dep"
  local id
  id=$(sbatch --parsable -J $name -p $part -w $node --mem=$mem --cpus-per-task=4 $d "$@" run_nnmm.slurm $p $seed $rep 5000 $role)
  if [ -z "$id" ]; then echo "SUBMIT FAILED: $name" >&2; exit 1; fi
  echo "$id,$name,$p,$seed,$rep,$role,$node,$mem,$dep" >> $LOG
  echo $id
}
lanedep() { if [ -n "$1" ]; then echo "afterany:$1"; else echo "$Z"; fi; }   # first job of a <node2> lane waits for Z
memof() { case $1 in 500) echo 20G;; 1000) echo 60G;; 1500) echo 120G;; 2000) echo 220G;; esac; }

# 1. timed lane on <node1>
prev=""
for p in 500 1000 1500 2000; do
  for rep in full pca100; do
    m=$(memof $p); [ $rep = pca100 ] && m=20G
    prev=$(sub spT_${p}_${rep} $p 1 $rep timed $NODE1 $m "${prev:+afterany:$prev}" --exclusive) || exit 1
  done
done

# 2. accuracy on <node2>, lanes 1 and 2: the first job of each lane waits for $Z (set above; empty = no wait)
prev=""
for s in 2 3; do
  prev=$(sub spA1_2000_full_s$s 2000 $s full acc $NODE2 220G "$(lanedep "$prev")") || exit 1
done
prev=""
for ps in 1500:2 1500:3 1000:2 1000:3; do
  p=${ps%%:*}; s=${ps##*:}
  prev=$(sub spA2_${p}_full_s$s $p $s full acc $NODE2 $(memof $p) "$(lanedep "$prev")") || exit 1
done

# 3. accuracy on <node2>, lane 3 (about 13 GiB each): starts now
prev=""
for ps in 500:2:full 500:3:full 500:2:pca100 500:3:pca100 1000:2:pca100 1000:3:pca100 1500:2:pca100 1500:3:pca100 \
          2000:2:pca100 2000:3:pca100; do
  IFS=: read p s rep <<< "$ps"
  prev=$(sub spA3_${p}_${rep}_s$s $p $s $rep acc $NODE2 20G "${prev:+afterany:$prev}") || exit 1
done
echo "submitted $(($(wc -l < $LOG) - 1)) jobs"
