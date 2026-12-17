#!/usr/bin/env bash
# Run the simulations listed in simulation_setup_files/simulations.csv. Each setup file holds 50 simulations.
#
# Usage: ./run_simulations.sh [options]
#   --only FIG[,FIG]   only the simulations these figures use, e.g. --only fig2,figS
#   --include-extra    also run the Figure 7 conditions that are not plotted
#   --parallel N       setup files to run at the same time (default 4)
#   --jar FILE         the ARCADE jar (default: $ARCADE_JAR)
#   --dry-run          list what would run, then stop
#
# Results go to data/simulations. Set NEUROBLAST_DATA to use another folder instead of data.
# Finished simulations are skipped, so an interrupted run can be started again.
# Needs Java 21 or newer. Set JAVA_BIN to use a Java that is not on your PATH.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
JAVA_BIN="${JAVA_BIN:-java}"
FIGURES="fig1 fig2 fig3 fig4 fig5 fig6 fig7 figS"
SEEDS=50
FINAL_TICK=002161

# Run one setup file. xargs calls the script again with --run-one for each of these.
run_one() {
    local setup="$1" cells="$2" output="$3" failures="$4"
    local name awake=()
    name="$(basename "$setup" .xml)"
    mkdir -p "$output"
    touch "$output/.running"
    echo "[$(date '+%H:%M:%S')] started  $name"
    # On a Mac, keep the computer awake during the run.
    if command -v caffeinate >/dev/null 2>&1; then awake=(caffeinate -i); fi
    if ${awake[@]+"${awake[@]}"} "$JAVA_BIN" -jar "$ARCADE_JAR" potts "$setup" "$output" \
        --loadpath "$cells" --locations > "$output/run.log" 2>&1; then
        rm -f "$output/.running"
        echo "[$(date '+%H:%M:%S')] finished $name"
    else
        echo "$name (see $output/run.log)" >> "$failures"
        echo "[$(date '+%H:%M:%S')] FAILED   $name"
    fi
}

is_finished() {
    local output="$1" kind count
    [[ -d "$output" && ! -e "$output/.running" ]] || return 1
    for kind in CELLS LOCATIONS; do
        count="$(find "$output" -maxdepth 1 -name "*_${FINAL_TICK}.${kind}.json" | wc -l)"
        [[ "$count" -eq "$SEEDS" ]] || return 1
    done
}

stop() { echo "$1" >&2; exit 2; }

if [[ "${1:-}" == "--run-one" ]]; then
    shift
    run_one "$@"
    exit 0
fi

ONLY=""
EXTRA=0
PARALLEL=4
JAR="${ARCADE_JAR:-}"
OUTPUT="${NEUROBLAST_DATA:-$ROOT/data}/simulations"
DRY_RUN=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --only|--parallel|--jar)
            [[ $# -ge 2 ]] || stop "$1 needs a value." ;;
    esac
    case "$1" in
        --only)          ONLY="$2"; shift 2 ;;
        --include-extra) EXTRA=1; shift ;;
        --parallel)      PARALLEL="$2"; shift 2 ;;
        --jar)           JAR="$2"; shift 2 ;;
        --dry-run)       DRY_RUN=1; shift ;;
        -h|--help)       sed -n '2,/^$/s/^# \{0,1\}//p' "${BASH_SOURCE[0]}"; exit 0 ;;
        *)               stop "Unknown option: $1. Try --help." ;;
    esac
done

[[ "$PARALLEL" =~ ^[1-9][0-9]*$ ]] || stop "--parallel needs a whole number above 0."
ONLY="${ONLY// /}"
[[ -z "$ONLY" || -n "${ONLY//,/}" ]] || stop "--only needs at least one figure."
for figure in ${ONLY//,/ }; do
    [[ " $FIGURES " == *" $figure "* ]] || stop "Unknown figure: $figure. Choose from $FIGURES."
done

# Columns: figure,panel,condition,rule,setup_file,initial_cells,output_folder,shown
SELECTED="$(awk -F, -v only=",$ONLY," -v extra="$EXTRA" '
    NR > 1 && (only == ",," || index(only, "," $1 ",")) && (extra || $8 == "yes") && !seen[$5]++ {
        print $5 "," $6 "," $7
    }' "$ROOT/simulation_setup_files/simulations.csv")"

echo "$(echo "$SELECTED" | wc -l | tr -d ' ') setup files, $SEEDS simulations each:"
while IFS=, read -r setup cells folder; do
    if is_finished "$OUTPUT/$folder"; then echo "  $setup (already finished)"; else echo "  $setup"; fi
done <<< "$SELECTED"
if [[ "$DRY_RUN" -eq 1 ]]; then exit 0; fi

java_version="$("$JAVA_BIN" -version 2>&1 | sed -n 's/.*version "\([0-9]*\).*/\1/p' | head -n 1 || true)"
if [[ -z "$java_version" || "$java_version" -lt 21 ]]; then
    stop "Java 21 or newer is needed (found: ${java_version:-none}). Set JAVA_BIN to its location."
fi
[[ -n "$JAR" && -f "$JAR" ]] || stop "ARCADE jar not found. Use --jar FILE or set ARCADE_JAR."

JAR="$(cd "$(dirname "$JAR")" && pwd)/$(basename "$JAR")"
mkdir -p "$OUTPUT"
OUTPUT="$(cd "$OUTPUT" && pwd)"
export JAVA_BIN ARCADE_JAR="$JAR"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
touch "$WORK/queue" "$WORK/failures"
while IFS=, read -r setup cells folder; do
    if ! is_finished "$OUTPUT/$folder"; then
        printf '%s\0' "$ROOT/$setup" "$ROOT/$cells" "$OUTPUT/$folder" "$WORK/failures" >> "$WORK/queue"
    fi
done <<< "$SELECTED"

if [[ ! -s "$WORK/queue" ]]; then
    echo "Nothing was run: all of these are already in $OUTPUT."
    echo "To run them yourself, set NEUROBLAST_DATA to a new folder. See README.md."
    exit 0
else
    xargs -0 -n 4 -P "$PARALLEL" /bin/bash "$ROOT/run_simulations.sh" --run-one < "$WORK/queue"
fi

if [[ -s "$WORK/failures" ]]; then
    echo "These did not finish:" >&2
    sed 's/^/  /' "$WORK/failures" >&2
    exit 1
fi
echo "All simulations finished. Results are in $OUTPUT"
