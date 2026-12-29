#!/bin/bash
# Compares every program with the version from before the clean-up.
#
# The old version comes from this repository's history. It is built with
# tests/original-fixes.patch, which holds the few one-line bug fixes that
# change results, so that everything else can be compared byte for byte.
set -u
cd "$(dirname "$0")/.."
root=$PWD
original_commit=94777b7
old=$root/build/original
work=$root/build/test
new=$root/bin

if [ ! -e "$old/ready" ]; then
  rm -rf "$old" && mkdir -p "$old"
  git cat-file -e $original_commit 2> /dev/null || { echo "make test needs a git clone of SOMatic with its full history"; exit 1; }
  git archive $original_commit bin | tar -x -C "$old" || exit 1
  patch -s -d "$old" -p1 < tests/original-fixes.patch || exit 1
  for source in "$old"/bin/*/main.cpp; do
    program=$(sed -n 's/^OUT_EXE = //p' "$(dirname "$source")/makefile")
    # Some compiled Linux programs are in the history. Elsewhere they would be
    # run instead of what is built here.
    rm -f "$(dirname "$source")/$program"
    echo "g++ -O3 -w -fpermissive -std=c++11 -pthread $source -o $(dirname "$source")/$program"
  done | xargs -P "$(getconf _NPROCESSORS_ONLN)" -I{} sh -c '{}' || exit 1
  touch "$old/ready"
fi

rm -rf "$work" && mkdir -p "$work"
data=$work/data
python3 tests/make_data.py "$data"
failures=0

report() {  # report <ok?> <name>
  if [ "$1" = 0 ]; then echo "same       $2"; else echo "DIFFERENT  $2"; failures=$((failures + 1)); fi
}

# both <name> <program> [arguments...]: runs old and new in their own folders,
# where the arguments write to relative paths, and compares the folders. The
# saved counts in temp_* are left out: the new ones also hold the total.
both() {
  local name=$1 program=$2; shift 2
  local folder=$work/${name// /_}
  mkdir -p "$folder/old" "$folder/new"
  (cd "$folder/old" && timeout 120 "$old/bin/$program" "$@" > "$folder/old.log" 2>&1 < /dev/null)
  (cd "$folder/new" && timeout 120 "$new/$program" "$@" ${extra:-} > "$folder/new.log" 2>&1)
  if [ -n "${any_order:-}" ]; then
    for file in "$folder"/old/* "$folder"/new/*; do sort -o "$file" "$file"; done
  fi
  [ -n "$(ls "$folder/new")" ] && diff -r -x "temp_*" "$folder/old" "$folder/new" > "$folder/diff"
  report $? "$name"
}

rna="-TrainingMatrix $data/rna.tsv" atac="-TrainingMatrix $data/atac.tsv"
map="-Trials 1 -Seed 5 -SOMFile out.som"

both "train Euclid"        trainThread/trainsom $rna  $map -Rows 10 -Cols 14 -Epochs 8 -Log2
both "train Pearson"       trainThread/trainsom $rna  $map -Rows 10 -Cols 14 -Epochs 8 -DistanceMetric Pearson
both "train Cosine"        trainThread/trainsom $rna  $map -Rows 10 -Cols 14 -Epochs 8 -DistanceMetric Cosine
both "train regions"       trainThread/trainsom $atac $map -Rows 12 -Cols 9 -Epochs 8 -Log2
both "train odd wide map"  trainThread/trainsom $rna  $map -Rows 5 -Cols 23 -Epochs 8 -LearningRate .35
both "train Ensembl"       trainThread/trainsom -TrainingMatrix "$data/rna_ensembl.tsv" $map -Rows 4 -Cols 5 -Epochs 8

rna_som=$work/train_Euclid/new/out.som atac_som=$work/train_regions/new/out.som ens_som=$work/train_Ensembl/new/out.som
both "score Euclid"   score/scoresom $rna -SOMFile $rna_som -ScoreFile out.score -col 14 -Log2
both "score Pearson"  score/scoresom $rna -SOMFile "$work/train_Pearson/new/out.som" -ScoreFile out.score -col 14 -DistanceMetric Pearson
both "score Cosine"   score/scoresom $rna -SOMFile "$work/train_Cosine/new/out.som" -ScoreFile out.score -col 14 -DistanceMetric Cosine
both "score regions"  score/scoresom $atac -SOMFile $atac_som -ScoreFile out.score -col 9 -Log2
both "score Ensembl"  score/scoresom -TrainingMatrix "$data/rna_ensembl.tsv" -SOMFile $ens_som -ScoreFile out.score -col 5

both "maps"           map/mapsom -SOMFile $rna_som -SampleList "$data/rna_samples.txt" -Prefix map_ -col 14
both "units RNA"      units/getunits -ScoreFile "$work/score_Euclid/new/out.score" -Rows 10 -Cols 14 -Prefix unit
both "units ATAC"     units/getunits -ScoreFile "$work/score_regions/new/out.score" -Rows 12 -Cols 9 -Prefix unit
both "units Ensembl"  units/getunits -ScoreFile "$work/score_Ensembl/new/out.score" -Rows 4 -Cols 5 -Prefix unit
rna_units=$work/units_RNA/new/unit atac_units=$work/units_ATAC/new/unit ens_units=$work/units_Ensembl/new/unit

both "cluster Euclid"       cluster/cluster -SOMFile $rna_som -Clusters1 c1 -Clusters2 c2 -Col 14
both "cluster Pearson"      cluster/cluster -SOMFile $rna_som -Clusters1 c1 -Clusters2 c2 -Col 14 -DistanceMetric Pearson
both "cluster unnormalized" cluster/cluster -SOMFile $atac_som -Clusters1 c1 -Clusters2 c2 -Col 9 -NoNormalize

for seed in 1 2 3; do
  export SOMATIC_SEED=$seed
  extra="-Seed $seed"
  both "metacluster Euclid $seed"  metasomThread/metasom -SOMFile $rna_som -Rows 10 -Cols 14 -Metaclusters 9 -MetaclustersEnd 9 -Trials 1 -Outfile meta -Dimensionality 7
  both "metacluster Pearson $seed" metasomThread/metasom -SOMFile $atac_som -Rows 12 -Cols 9 -Metaclusters 6 -MetaclustersEnd 6 -Trials 1 -Outfile meta -DistanceMetric Pearson
  both "metacluster many $seed"    metasomThread/metasom -SOMFile $rna_som -Rows 10 -Cols 14 -Metaclusters 40 -MetaclustersEnd 40 -Trials 1 -Outfile meta
done
extra=
rna_meta=$work/metacluster_Euclid_1/new/meta atac_meta=$work/metacluster_Pearson_1/new/meta
both "metacluster genes" metasomgene/metasomgene -UnitPrefix $rna_units -MetaclusterFile $rna_meta -OutPrefix . -Rows 10 -Cols 14 -Metaclusters 9

both "genes OneClosest" genes/getgenes -GTFFile "$data/genes.gtf" -InputPrefix $atac_units -OutputPrefix gene -Rows 12 -Cols 9 -Method OneClosest
both "genes TwoClosest" genes/getgenes -GTFFile "$data/genes.gtf" -InputPrefix $atac_units -OutputPrefix gene -Rows 12 -Cols 9 -Method TwoClosest

link="-UnitPrefix1 $atac_units -Row1 12 -Col1 9 -UnitPrefix2 $rna_units -Row2 10 -Col2 14 -Output links -GTFFile $data/genes.gtf -GeneIDType gene_name"
both "link OneClosest"   LinkUnits/LinkUnits $link
both "link TwoClosest"   LinkUnits/LinkUnits $link -Algorithm TwoClosest
both "link short range"  LinkUnits/LinkUnits $link -SearchRange 60000
both "link RNA to RNA"   LinkUnits/LinkUnits -Type RNAxRNA -UnitPrefix1 $rna_units -Row1 10 -Col1 14 -UnitPrefix2 $rna_units -Row2 10 -Col2 14 -Output links
links=$work/link_OneClosest/new/links
both "link metaclusters" LinkMeta/LinkMeta -FusionFile $links -ClusterFile1 $atac_meta -ClusterFile2 $rna_meta -Output pairs
analyze="-FusionFile $links -FusionClusterFile $work/link_metaclusters/new/pairs -ClusterNum1 6 -ClusterNum2 9 -OutputPrefix ."
both "link analysis"     LinkAnalyze/LinkAnalyze $analyze
both "link analysis fused" LinkAnalyze/LinkAnalyze $analyze -Fuse

both "partition"      partition/partition -PeakDataFile "$data/peaks.list" -Output partitions
both "region counts"  regionCounts/regionCounts -RawDataFile "$data/sams.list" -Partitions "$work/partition/new/partitions" -Output matrix

echo "$work/maps/new/map_sample1" > "$work/list1"
printf '%s\n' "$work/maps/new/map_sample2" "$work/maps/new/map_sample3" > "$work/list2"
both "map difference" diffmap/diffmap "$work/list1" "$work/list2" out 0
both "map log ratio"  diffmap/diffmap "$work/list1" "$work/list2" out 1

# Terms with equal p-values can come in either order.
any_order=yes
both "GO terms" GO/getGO -Rows 4 -Cols 5 -GenePrefix $ens_units -Gene2GO "$data/gene2go" -GeneInfo "$data/gene_info" -GOFile "$data/go.obo" -OutputPrefix GO -OutputTotals totals

any_order=

# The same seed gives the same map with any number of trials and threads.
"$new/trainThread/trainsom" $rna -Rows 6 -Cols 8 -Epochs 3 -Trials 6 -Seed 3 -Threads 1 -SOMFile "$work/t1.som" > /dev/null
"$new/trainThread/trainsom" $rna -Rows 6 -Cols 8 -Epochs 3 -Trials 6 -Seed 3 -Threads 4 -SOMFile "$work/t4.som" > /dev/null
cmp -s "$work/t1.som" "$work/t4.som"
report $? "seed with several trials and threads"

# The GPU path, on whatever OpenCL device there is. pocl offers the processor
# as one, so this also runs on a computer without a GPU.
if "$new/trainThread/trainsom" -ListDevices > "$work/devices" 2>&1 && [ -s "$work/devices" ]; then
  echo "OpenCL device: $(head -1 "$work/devices")"
  gpu="-Rows 10 -Cols 14 -Epochs 8 -Seed 5 -Device gpu -GPU 0"
  for metric in Euclid Pearson Cosine; do
    [ $metric = Euclid ] && options=-Log2 || options=
    "$new/trainThread/trainsom" $rna $gpu -Trials 1 -DistanceMetric $metric $options -SOMFile "$work/gpu.som" > "$work/gpu.log" 2>&1
    cmp -s "$work/gpu.som" "$work/train_$metric/new/out.som"
    report $? "OpenCL $metric"
  done
  for device in cpu "gpu -GPU 0"; do
    "$new/trainThread/trainsom" $rna -Rows 6 -Cols 8 -Epochs 3 -Trials 6 -Seed 3 -Device $device -SOMFile "$work/${device%% *}.som" > /dev/null 2>&1
  done
  cmp -s "$work/cpu.som" "$work/gpu.som"
  report $? "OpenCL with several trials"
else
  echo "skipped    OpenCL: no device found"
fi

if [ $failures = 0 ]; then echo "All the same."; else echo "$failures different. See $work"; exit 1; fi
