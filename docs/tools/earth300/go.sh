# go.sh <pictures out> <name lat lon>... : build, bake, compare
S=/tmp/claude-0/s/054784669855/scratchpad; E=$S/earth300; cd /home/user/realmgenesis
timeout 200 $S/fast.sh build --release -p rg-pipeline --example regional_bake 2>&1 | grep -A9 "^error\|^warning"; cp $S/tgt/ui/release/examples/regional_bake $E/bake; cd $E
out=$1; shift; names=
while [ $# -gt 0 ]; do names="$names $1"; env ${SRC:-RG_WORLD=$S/see/w.rgworld} RG_RIVERS=0 ./bake ${SEED:-0} $2 $3 300 1024 new/$1 >new/$1.log 2>&1 & shift 3; done; wait
python3 sh2.py $out $names Alps; python3 reach.py $names | tail -n +2
