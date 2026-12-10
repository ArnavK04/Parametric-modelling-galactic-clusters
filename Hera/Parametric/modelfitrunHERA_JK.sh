#!/bin/bash
#PBS -q workq
#PBS -N pm_HERA_Parametric_JK_all
#PBS -l nodes=comp1:ppn=32
#PBS -V

# Jackknife run: for each system ID k, leave out system k from HERA_images.txt
# (comment its rows with '#', shift the numbering of later systems down by 1),
# set the lens name to Hera_Parametric_JK_k in HERA_input.yaml, run fitHERA.jl.

WORKDIR=/home/arnav/Parametric/Parametric-modelling-galactic-clusters/Hera/Parametric
LOGDIR=/home/arnav/Parametric/logfiles
JULIA=~/.juliaup/bin/julia
ENVDIR=/home/arnav/UpdatedLensFactoryEnv

cd "$WORKDIR" || exit 1

IMAGES=HERA_images.txt
YAML=HERA_input.yaml
FULL=HERA_images_full.txt     # backup of the image list as it is at job start
YORIG=HERA_input.yaml.orig    # backup of the yaml as it is at job start

# Fresh backups every job (overwrites any old ones)
cp "$IMAGES" "$FULL" && cp "$YAML" "$YORIG" || exit 1

# Restore the original files when the job ends (even on failure)
trap 'cp "$FULL" "$IMAGES"; cp "$YORIG" "$YAML"; rm -f "$FULL" "$YORIG"' EXIT

# Unique system IDs from column 1 (ignoring comment/blank lines)
IDS=$(awk '!/^[[:space:]]*#/ && NF {print $1}' "$FULL" | sort -nu)
[ -n "$IDS" ] || { echo "No systems found" >&2; exit 1; }
KFULL=$(( $(echo "$IDS" | tail -n1) + 1 ))   # max ID + 1 -> leaves nothing out
echo "Found systems: $(echo $IDS) ; full-sample run uses k=$KFULL"

mkdir -p "$LOGDIR/logfiles" "$LOGDIR/errfiles"

# One log file and one err file for the whole run
LOGNAME="Hera_Parametric_JK_all"
exec > "$LOGDIR/logfiles/${LOGNAME}.log" 2> "$LOGDIR/errfiles/${LOGNAME}.err"

for k in $KFULL $IDS; do
    echo "=== $(date) : leaving out system $k (Hera_Parametric_JK_${k}) ==="
    echo "=== $(date) : leaving out system $k (Hera_Parametric_JK_${k}) ===" >&2

    # 1) Build the image file for this jackknife:
    #    column1 == k  -> line commented with '#'
    #    column1 >  k  -> column1 decremented by 1
    #    column1 <  k  -> unchanged
    awk -v k="$k" '
        /^[[:space:]]*#/ || !NF { print; next }
        $1 == k { print "#" $0; next }
        $1 > k  { $1 = $1 - 1 }
        { print }' "$FULL" > "$IMAGES"

    # 2) Update the lens name number in the yaml (Hera_Parametric_JK_<number>)
    cp "$YORIG" "$YAML"
    sed -i -E "s/^([[:space:]]*lens:[[:space:]]*Hera_Parametric_JK_)[0-9]+/\1${k}/" "$YAML"
    if ! grep -qE "lens:[[:space:]]*Hera_Parametric_JK_${k}([^0-9]|$)" "$YAML"; then
        echo "yaml lens substitution failed for system $k, skipping" | tee /dev/stderr
        continue
    fi

    # 3) Run the fit (output goes to the single log/err files set above)
    "$JULIA" --project="$ENVDIR" -t 32 fitHERA.jl
    echo "    julia exit status for system $k: $?"
done

echo "=== All done: $(date) ==="