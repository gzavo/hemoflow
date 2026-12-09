#!/bin/bash
# Runs the verification cases (the *_verification.config / *_verification.xml files, 0.1 mm voxels):
# voxelize, solve, post-process, and keeps one log per step.
#
#   tests/verification/run_verification.sh --build build-gpu --np 16 --tag gpu_verification
#
# Options
#   --build DIR     build directory with hemoFlow (default: build)
#   --np N          MPI ranks (default: 8)
#   --cases LIST    comma separated subset of pipe,pipe_stent,newtonian,carreau,flow_split,aneurisk (default: all)
#   --tag NAME      results go to tests/verification/output/NAME (default: <build>_<date>)
#   --skip-run      voxelize and solve nothing, only post-process existing outputs
#   --overwrite     run cases again whose result CSV already exists in the output directory (default: skip them)
#   --force-vox     voxelize even if the .npz file exists
#   --env NAME      conda environment of the Python scripts (default: hemoflow)
#
# A build directory whose name contains "gpu" is started directly as a single process (no mpirun, --np ignored).
# A failing case does not stop the others; the summary at the end lists the status of every step.
set -u

V_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(dirname "$(dirname "$V_DIR")")
BUILD=build; NP=8; CASES=pipe,pipe_stent,newtonian,carreau,flow_split,aneurisk; TAG=""
SKIP_RUN=0; OVERWRITE=0; FORCE_VOX=0; ENV=hemoflow

while [ $# -gt 0 ]; do
    case $1 in
        --build) BUILD=$2; shift 2;;
        --np) NP=$2; shift 2;;
        --cases) CASES=$2; shift 2;;
        --tag) TAG=$2; shift 2;;
        --skip-run) SKIP_RUN=1; shift;;
        --force-vox) FORCE_VOX=1; shift;;
        --overwrite) OVERWRITE=1; shift;;
        --env) ENV=$2; shift 2;;
        -h|--help) sed -n '2,17p' "$0"; exit 0;;
        *) echo "Unknown option $1" >&2; exit 2;;
    esac
done

[ -d "$BUILD" ] || BUILD=$ROOT/$BUILD
EXE=$BUILD/hemoFlow
[ -x "$EXE" ] || [ $SKIP_RUN -eq 1 ] || { echo "No executable $EXE" >&2; exit 2; }
TAG=${TAG:-$(basename "$BUILD")_$(date +%Y%m%d)}
OUT=$V_DIR/output/$TAG
LOGS=$OUT/logs
mkdir -p "$LOGS"

{   # run description for collect_verification.py
    echo "date=$(date -Iseconds)"
    echo "git_commit=$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null)$(git -C "$ROOT" diff --quiet 2>/dev/null || echo ' (modified)')"
    echo "host=$(hostname)"
    echo "cpu=$(lscpu 2>/dev/null | sed -n 's/^Model name: *//p' | head -1), $(nproc) threads"
    echo "gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | paste -sd, -)"
    echo "build=$(basename "$BUILD")"
    echo "np=$NP"
} > "$OUT/meta.txt"

# GPU builds run as one process without mpirun (one GPU); only the CPU builds are launched through mpirun
case $(basename "$BUILD") in
    *gpu*) LAUNCH=(); NP=1;;
    *)     LAUNCH=(mpirun -np "$NP");;
esac
PY=(conda run --no-capture-output -n "$ENV" python)

SUMMARY=()
note() { SUMMARY+=("$(printf '%-34s %s' "$1" "$2")"); }

# step LABEL LOGFILE DIR CMD...: runs CMD in DIR, logs it, records the status and the wall time
step() {
    local label=$1 log=$2 dir=$3; shift 3
    local t0=$SECONDS
    echo ">>> $label"
    ( cd "$dir" && "$@" ) > "$LOGS/$log" 2>&1
    local rc=$?
    note "$label" "$([ $rc -eq 0 ] && echo ok || echo "FAILED ($rc, see logs/$log)") [$((SECONDS - t0)) s]"
    return $rc
}

# voxelize DIR CONFIG NPZ: skipped when the geometry file exists (--force-vox overrides)
voxelize() {
    if [ $FORCE_VOX -eq 0 ] && [ -f "$1/input/$3" ]; then return 0; fi
    step "voxelize $2" "vox_$2.log" "$1/input" "${PY[@]}" "$ROOT/preprocessor/main.py" "./$2"
}

# run_case CASE: voxelize, solve and post-process one case. The solver config is <case>_verification.xml.
run_case() {
    local c=$1 n=${1}_verification d=$V_DIR/0-pipe geom=pipe out=output_verification marker
    case $c in
        pipe)       marker=pipe_pressure_drop_verification.csv;;
        pipe_stent) marker=pipe_stent_pressure_drop_verification.csv; out=output_stent_verification;;   # pipe geometry (with the curved stent) plus stent resistance
        newtonian|carreau) marker=carreau_profile_${n}.csv;;
        flow_split) d=$V_DIR/1-flow_split geom=branch; marker=murray_summary_verification.csv;;
        aneurisk)   d=$V_DIR/2-aneurisk_C0002 geom=C0002; marker=aneurisk_sac_static_verification.csv;;
        *) echo "Unknown case $c" >&2; note "case $c" "unknown"; return;;
    esac
    # A case whose result CSV is already there is skipped, unless --overwrite is given
    if [ $OVERWRITE -eq 0 ] && [ $SKIP_RUN -eq 0 ] && [ -f "$OUT/$marker" ]; then
        note "$n" "skipped ($marker exists, use --overwrite)"; return
    fi

    local cfg=input_${geom}_vox_verification.config npz=vox_${geom}_verification_c.npz
    if [ $SKIP_RUN -eq 0 ]; then
        voxelize "$d" "$cfg" "$npz" || return
        step "solve $n" "solve_$n.log" "$d" "${LAUNCH[@]}" "$EXE" "$n.xml" || return
    fi

    local post=(step "post $n" "post_$n.log" "$d" "${PY[@]}")
    case $c in
        pipe|pipe_stent)
            "${post[@]}" pressure_drop.py . --npz "input/$npz" --output "$out" --csv "$OUT/$marker";;
        newtonian)
            "${post[@]}" carreau_profile.py "$n.xml" --csv "$OUT/carreau_summary_verification.csv" --profile-csv "$OUT/$marker";;
        carreau)   # with the lumen-area radius, and with the radius calibrated on the Newtonian twin
            step "post $n (lumen radius)" "post_${n}_lumen.log" "$d" "${PY[@]}" carreau_profile.py "$n.xml" \
                --csv "$OUT/carreau_summary_verification.csv"
            "${post[@]}" carreau_profile.py "$n.xml" --calibrate newtonian_verification.xml \
                --csv "$OUT/carreau_summary_verification.csv" --profile-csv "$OUT/$marker";;
        flow_split)
            "${post[@]}" Murray_check.py . --npz "input/$npz" --output "$out" \
                --csv "$OUT/murray_flows_verification.csv" --summary-csv "$OUT/$marker";;
        aneurisk)
            # one run of 3 heart cycles: all values go to the CSV and the plot, the verification number is the mean of the last cycle
            "${post[@]}" "$ROOT/utils/sack_mean_velocity.py" "$out" input/C0002_aneurysm_sac.stl --last-fraction 0.3333 \
                -o "$OUT/aneurisk_sac_velocity_verification.csv" -s "$OUT/$marker"
            step "plot $n" "plot_$n.log" "$d" "${PY[@]}" "$V_DIR/plot_sac_cycles.py" "$n.xml" \
                "$OUT/aneurisk_sac_velocity_verification.csv" "$OUT/aneurisk_sac_velocity_verification.png";;
    esac
}

# The Carreau post-processing needs the Newtonian twin, so it runs first
ORDER=(pipe pipe_stent newtonian carreau flow_split aneurisk)
for c in "${ORDER[@]}"; do
    case ",$CASES," in *",$c,"*) run_case "$c";; esac
done

echo; echo "=== Verification summary ($TAG) ==="
printf '%s\n' "${SUMMARY[@]}" | tee "$OUT/summary.txt"
echo "Logs and results: $OUT"

"${PY[@]}" "$V_DIR/collect_verification.py" "$OUT" 2>&1 | tee -a "$OUT/summary.txt"
