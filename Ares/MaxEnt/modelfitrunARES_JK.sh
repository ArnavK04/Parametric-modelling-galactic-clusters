#!/bin/bash
#PBS -q workq
#PBS -N pm_ARES_MaxEnt_JK_all
#PBS -l nodes=comp1:ppn=1
#PBS -V

# Jackknife run: for k = 1..N, leave out system k from ARES_images.txt
# (comment its rows with '#', shift the numbering of later systems down by 1),
# set the lens name to Ares_MaxEnt_JK_k in ARES_input.yaml, run fitARES.jl.

WORKDIR=/home/arnav/Parametric/Parametric-modelling-galactic-clusters/Ares/MaxEnt
LOGDIR=/home/arnav/Parametric/logfiles
JULIA=~/.juliaup/bin/julia
ENVDIR=/home/arnav/UpdatedLensFactoryEnv

cd "$WORKDIR" || exit 1

IMAGES=ARES_images.txt
FULL=ARES_images_full.txt     # pristine copy of the full image list
YAML=ARES_input.yaml

# Keep a pristine copy the first time; always rebuild from it afterwards
[ -f "$FULL" ] || cp "$IMAGES" "$FULL"
[ -f "${YAML}.orig" ] || cp "$YAML" "${YAML}.orig"

# Restore the original files when the job ends (even on failure)
trap 'cp "$FULL" "$IMAGES"; cp "${YAML}.orig" "$YAML"' EXIT

# Number of systems = largest value in column 1 (ignoring comment lines)
NSYS=$(awk '!/^#/ && NF { if ($1 > m) m = $1 } END { print m }' "$FULL")
echo "Found $NSYS systems"

mkdir -p "$LOGDIR/logfiles" "$LOGDIR/errfiles"

# One log file and one err file for the whole run
LOGNAME="ARES_MaxEnt_JK_all"
exec > "$LOGDIR/logfiles/${LOGNAME}.log" 2> "$LOGDIR/errfiles/${LOGNAME}.err"

for k in $(seq 1 "$NSYS"); do
    echo "=== $(date) : leaving out system $k (Ares_MaxEnt_JK_${k}) ==="
    echo "=== $(date) : leaving out system $k (Ares_MaxEnt_JK_${k}) ===" >&2

    # 1) Build the image file for this jackknife:
    #    column1 == k  -> line commented with '#'
    #    column1 >  k  -> column1 decremented by 1
    #    column1 <  k  -> unchanged
    awk -v k="$k" '
        {
            match($0, /[0-9]+/)
            n = substr($0, RSTART, RLENGTH) + 0
            if (n == k) {
                print "#" $0
            } else if (n > k) {
                print substr($0, 1, RSTART-1) (n-1) substr($0, RSTART+RLENGTH)
            } else {
                print $0
            }
        }' "$FULL" > "$IMAGES"

    # 2) Update the lens name number in the yaml (Ares_MaxEnt_JK_<number>)
    cp "${YAML}.orig" "$YAML"
    sed -i -E "s/(lens: Ares_MaxEnt_JK_)[0-9]+/\1${k}/" "$YAML"

    # 3) Run the fit (output goes to the single log/err files set above)
    "$JULIA" --project="$ENVDIR" -t 1 fitARES.jl
    echo "    julia exit status for system $k: $?"
done

echo "=== All done: $(date) ==="