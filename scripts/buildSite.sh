#!/bin/bash
# Trains a SOM and builds the website that shows it.
set -eu

usage() {
  cat <<USAGE
Usage: $(basename "$0") [required options] [options]
Required Options:
-SOMName <SOM name>
-Matrix <Training Matrix File Location>
-Rows <Number of Rows you'd like in your SOM>
-Cols <Number of Columns you'd like in your SOM>
-SampleList <File with list of samples>
-Epochs <Number of Epochs for your SOM> or -Timesteps <Number of rows to show in total>
-Trials <Number of trials you'd like to run.  The best SOM will be chosen.>
Options:
-ScoreMatrix <Matrix to put on the finished SOM, if not the training matrix>
-LearningRate <Learning Rate for your program. default .2>
-DistanceMetric <[Euclid],Pearson,Cosine>
-Log2 <Log2(x+1) correct data>
-Seed <Number that makes a run repeatable>
-Threads <Number of processor threads. default all>
-GPU <Train on the GPU>
-Precision <double or float, on the GPU. default double. Apple GPUs need float>
USAGE
  exit "$1"
}
[ $# -eq 0 ] && usage 0

SOMName= Matrix= ScoreMatrix= Rows= Cols= SampleList= Trials=
Train=() Both=()
while [ $# -gt 0 ]; do
  case "$1" in
    -SOMName) SOMName=$2; shift;;
    -Matrix) Matrix=$2; shift;;
    -ScoreMatrix) ScoreMatrix=$2; shift;;
    -Rows) Rows=$2; shift;;
    -Cols) Cols=$2; shift;;
    -SampleList) SampleList=$2; shift;;
    -Trials) Trials=$2; shift;;
    -Epochs|-Timesteps|-LearningRate|-Seed|-Precision) Train+=("$1" "$2"); shift;;
    -DistanceMetric|-Threads) Both+=("$1" "$2"); shift;;
    -Log2) Both+=(-Log2);;
    -Sparse) Both+=(-DistanceMetric Cosine);;  # its name until 2024
    -GPU) Train+=(-Device gpu);;
    *) echo "Unknown option $1" >&2; usage 1 >&2;;
  esac
  shift
done
for required in SOMName Matrix Rows Cols SampleList Trials; do
  [ -n "${!required}" ] || { echo "Missing -$required" >&2; exit 1; }
done
case "$SOMName" in */*|.*) echo "-SOMName is a name, not a folder" >&2; exit 1;; esac
[[ "$Rows$Cols" =~ ^[0-9]+$ ]] || { echo "-Rows and -Cols must be numbers" >&2; exit 1; }

Site=../$SOMName
if [ -e "$Site" ] && [ ! -e "$Site/options.js" ]; then
  echo "$Site exists and is not a SOM website. Choose another -SOMName" >&2
  exit 1
fi

# Sample names without old line ends or stray spaces.
Samples=$(mktemp)
trap 'rm -f "$Samples"' EXIT
tr '\r' '\n' < "$SampleList" | awk 'NF {$1=$1; print}' > "$Samples"

# Train first, so that an old website is only replaced when there is a new SOM.
../bin/trainThread/trainsom -Rows "$Rows" -Cols "$Cols" -TrainingMatrix "$Matrix" -SOMFile "$Site.som" -Trials "$Trials" \
  ${Train[@]+"${Train[@]}"} ${Both[@]+"${Both[@]}"}
../bin/score/scoresom -SOMFile "$Site.som" -TrainingMatrix "${ScoreMatrix:-$Matrix}" -ScoreFile "$Site.score" ${Both[@]+"${Both[@]}"}

rm -rf "$Site"
mkdir "$Site"
tar -zxf ../Som_Package.tgz -C "$Site" --strip-components=1
cp "$Samples" "$Site/data/sample.list"
chmod 644 "$Site/data/sample.list"
sed -i.bak -e "s/mapRows = 20/mapRows = $Rows/" -e "s/mapCols = 50/mapCols = $Cols/" "$Site/options.js"
rm "$Site/options.js.bak"
../bin/map/mapsom -SOMFile "$Site.som" -SampleList "$Samples" -Prefix "$Site/data/som/"
mv "$Site/data/som/summery.map" "$Site/data/map_summery.map"
../bin/units/getunits -ScoreFile "$Site.score" -Rows "$Rows" -Cols "$Cols" -Prefix "$Site/data/som/units/unit"
cp "$Site.som" "$Site/data/out.som"
