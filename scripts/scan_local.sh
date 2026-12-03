#!/usr/bin/env bash
#
# scan_local.sh — run N independent single-event jobs in parallel on this node,
# collected into ONE directory for the scan.
#
# WHY THIS EXISTS
# ---------------
# Geant4 MT is not compiled into the container and rebuilding it is not
# recommended (docs/scaleup.md §2), so one `run_sim.sh` invocation is ONE
# process running its `/run/beamOn N` events strictly sequentially. A 5-event
# reference point therefore costs ~3.5 h of wall time on a node with 256 idle
# cores. Splitting those events across processes is the whole point here:
# 5 jobs x 1 event in parallel is ~42 min instead of ~3.5 h, same statistics.
#
# It also buys an HONEST error bar. A single run's quoted "+- x %" is the s.e.m.
# over the events *inside* that run, and without --seed every run is
# bit-identical, so repeating one tells you nothing. Distinct seeds give genuine
# spread — see AnalysisTools/scan_summary.py, which pools the jobs.
#
# OUTPUT LAYOUT
#   outputs/20260911-150000_throwProton_collect_pai_nominal_scan/
#     scan.txt                     <- what was run: command, env, jobs, timing
#     summary.txt                  <- scan_summary.py output, written at the end
#     20260911-150001_throwProton_collect_pai_s000/   <- ordinary run dirs,
#     20260911-150001_throwProton_collect_pai_s001/      each complete with
#     ...                                                config/ and plots/
#
# USAGE
#   scripts/scan_local.sh <macro> <tag> [njobs] [nparallel] [-- <run_sim.sh args>]
#
#   <macro>      macro name or path, as for run_sim.sh
#   <tag>        names the scan directory; jobs inside are tagged sNNN
#   njobs        number of single-event jobs (default 8)
#   nparallel    max concurrent jobs (default: njobs, capped at 32)
#   -- ...       everything after -- is passed through to run_sim.sh
#
# Environment knobs (RISQ_*, G4CMP_*, G4LATTICEDATA) are inherited by every job:
#
#   RISQ_SIO2_LATTICE=1 RISQ_MAX_TRACK_TIME_NS=4000 \
#   RISQ_PAI=pai_photon RISQ_PAI_PARTICLES=proton \
#   G4CMP_PHON_BOUNCES=500 G4LATTICEDATA="$PWD/CrystalMapsVariants/silica" \
#     scripts/scan_local.sh throwProton_collect_pai.mac nominal 8 8
#
# Each job runs ONE event (--beamon 1). Pass `-- --beamon 5` to override.
#
# CAP -P AT 32, NOT 256. See docs/scaleup.md §5: the binding constraint is the
# NFS share and the output volume, not cores. 256-way is a filesystem hazard,
# not a throughput win.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NANOW_PY="${NANOW_PY:-$HOME/micromamba/envs/nanow/bin/python}"

MACRO_ARG="${1:-}"; TAG="${2:-}"; NJOBS="${3:-8}"; NPAR="${4:-}"
if [[ -z "$MACRO_ARG" || -z "$TAG" ]]; then
  sed -n '2,48p' "$0" >&2
  exit 2
fi
shift $(( $# < 4 ? $# : 4 ))
# Anything after a literal -- goes to run_sim.sh verbatim.
EXTRA=()
if [[ "${1:-}" == "--" ]]; then shift; EXTRA=("$@"); fi

[[ "$NJOBS" =~ ^[1-9][0-9]*$ ]] || { echo "scan_local.sh: njobs must be a positive integer" >&2; exit 2; }
NPAR="${NPAR:-$NJOBS}"
[[ "$NPAR" =~ ^[1-9][0-9]*$ ]] || { echo "scan_local.sh: nparallel must be a positive integer" >&2; exit 2; }
if (( NPAR > 32 )); then
  echo "scan_local.sh: capping concurrency at 32 (was $NPAR) — see docs/scaleup.md §5" >&2
  NPAR=32
fi

# ── Disk guard ───────────────────────────────────────────────────────────────
# A scan must never be the thing that takes /home/users to 100%. The share sits
# at ~98% in normal operation, so this is a real risk, not a formality.
AVAIL_GB=$(df -BG --output=avail "$REPO" | tail -1 | tr -dc '0-9')
MIN_GB="${RISQ_SCAN_MIN_FREE_GB:-200}"
if (( AVAIL_GB < MIN_GB )); then
  echo "scan_local.sh: only ${AVAIL_GB}G free on the share (need ${MIN_GB}G) — refusing." >&2
  echo "  override with RISQ_SCAN_MIN_FREE_GB=<n>, or set RISQ_SCAN_OUTPUT_ROOT to /ceph." >&2
  exit 1
fi

if [[ "${RISQ_NTUPLE_MODE:-reduced}" == "full" ]]; then
  echo "scan_local.sh: WARNING — RISQ_NTUPLE_MODE=full writes GB-scale ntuples." >&2
  echo "  $NJOBS jobs of that will hurt. Ctrl-C now if unintended." >&2
  sleep 5
fi

# ── One directory for the whole scan ─────────────────────────────────────────
# Each job is still an ordinary, self-contained run directory; they are simply
# nested under this one instead of scattered through outputs/. run_sim.sh honours
# $RISQ_OUTPUT_ROOT, and binds it into the container, so this also works when the
# root is somewhere else entirely (e.g. /ceph).
MACRO_NAME="$(basename "$MACRO_ARG" .mac)"
SCAN_ROOT="${RISQ_SCAN_OUTPUT_ROOT:-$REPO/outputs}"
SCAN_DIR="$SCAN_ROOT/$(date +%Y%m%d-%H%M%S)_${MACRO_NAME}_${TAG}_scan"
mkdir -p "$SCAN_DIR"

echo "scan_local.sh: $NJOBS job(s), $NPAR at a time, macro $MACRO_ARG"
echo "scan_local.sh: scan dir ${SCAN_DIR#"$REPO"/}"
echo "scan_local.sh: ${AVAIL_GB}G free; extra run_sim args: ${EXTRA[*]:-<none>}"
START=$(date +%s)

# run_sim.sh derives its directory name from date +%Y%m%d-%H%M%S, so jobs
# starting in the same second WOULD collide — the per-job sNNN tag is the only
# thing keeping them apart (docs/scaleup.md §4.1; observed in practice
# 2026-09-11). Do not remove it.
#
# Default to one event per job; a caller-supplied --beamon in EXTRA wins,
# because run_sim.sh's arg loop takes the last occurrence.
FAILED=0
seq 0 $((NJOBS-1)) \
  | RISQ_OUTPUT_ROOT="$SCAN_DIR" xargs -P "$NPAR" -I{} bash -c '
      i="$1"; repo="$2"; macro="$3"; shift 3
      seed=$(( 100000 + 2*i ))
      jobtag="s$(printf %03d "$i")"
      if "$repo/scripts/run_sim.sh" "$macro" \
             --seed "$seed" --beamon 1 --plots --tag "$jobtag" "$@" \
             > /dev/null 2>&1; then
        echo "  job $i ok     (seed $seed)"
      else
        echo "  job $i FAILED (seed $seed) — see the ${jobtag} run dir, config/run.log" >&2
        exit 1
      fi
    ' _ {} "$REPO" "$MACRO_ARG" "${EXTRA[@]+"${EXTRA[@]}"}" || FAILED=1

ELAPSED=$(( $(date +%s) - START ))

# ── Record what this scan was ────────────────────────────────────────────────
# Per-job provenance.txt already carries the full env and diff; this is the
# scan-level view, so the directory explains itself without opening a job.
{
  echo "scan      : $(basename "$SCAN_DIR")"
  echo "date      : $(date -Is)"
  echo "host      : $(hostname)"
  echo "macro     : $MACRO_ARG"
  echo "jobs      : $NJOBS  ($NPAR concurrent, 1 event each unless overridden)"
  echo "extra args: ${EXTRA[*]:-<none>}"
  printf 'elapsed   : %dh%02dm%02ds\n' $((ELAPSED/3600)) $((ELAPSED%3600/60)) $((ELAPSED%60))
  echo
  # NB these are the values the CALLER set, sampled before run_sim.sh applies
  # the nominal defaults — so "<unset>" here does NOT mean the knob was unset
  # during the run. The resolved values are in each job's config/provenance.txt,
  # and that file is the authority. Recording the caller's side is still worth
  # doing: it is what distinguishes a deliberate override from a default.
  echo "--- knobs explicitly set by the caller ---"
  echo "    (unset => run_sim.sh nominal default applied; see a job's"
  echo "     config/provenance.txt for the values actually used)"
  for v in RISQ_NOMINAL RISQ_SIO2_LATTICE RISQ_MAX_TRACK_TIME_NS RISQ_PAI \
           RISQ_PAI_PARTICLES RISQ_FILM_ABSORPTION RISQ_WIRE_REFLPROB \
           RISQ_NTUPLE_MODE RISQ_NUM_STRIPS RISQ_SIO2_MAX_STEP_NM RISQ_BUILD_DIR G4CMP_PHON_BOUNCES \
           G4CMP_MAKE_PHONONS G4CMP_MIN_GENPARTICLES G4LATTICEDATA; do
    echo "  $v = ${!v:-<unset>}"
  done
  echo
  echo "--- resolved values (from job s000) ---"
  sed -n '/^RISQ_SIO2_LATTICE/,/^random seed/p' \
      "$SCAN_DIR"/*_s000/config/provenance.txt 2>/dev/null | sed 's/^/  /' \
    || echo "  (job s000 provenance not found)"
} > "$SCAN_DIR/scan.txt"

printf 'scan_local.sh: finished in %dh%02dm%02ds\n' \
       $((ELAPSED/3600)) $((ELAPSED%3600/60)) $((ELAPSED%60))

# ── Pool the jobs ────────────────────────────────────────────────────────────
if [[ -x "$NANOW_PY" ]]; then
  if "$NANOW_PY" "$REPO/AnalysisTools/scan_summary.py" "$SCAN_DIR" \
       > "$SCAN_DIR/summary.txt" 2>&1; then
    cat "$SCAN_DIR/summary.txt"
  else
    echo "scan_local.sh: WARNING — scan_summary.py failed, see $SCAN_DIR/summary.txt" >&2
  fi
else
  echo "scan_local.sh: nanow python not found at $NANOW_PY — skipping summary" >&2
fi

echo "scan_local.sh: ${SCAN_DIR#"$REPO"/}"

if (( FAILED )); then
  echo "scan_local.sh: at least one job failed — see the messages above." >&2
  exit 1
fi
