#!/usr/bin/env bash
#
# run_sim.sh — run a RISQTutorial macro into a self-contained, bookkept output
# directory, so every result carries the config that produced it.
#
# Layout produced (one directory per run, never overwritten):
#
#   outputs/20260814-171500_throwProton_cuts/
#     phonon_steps.root      <- simulation output
#     config/
#       macro.mac            <- exact copy of the macro that was run
#       provenance.txt       <- git commit, dirty flag, date, host, container
#       geometry.txt         <- the "### ..." setup lines (cuts, limits, geometry)
#       run.log              <- full stdout/stderr
#     plots/                 <- populated by --plots
#
# The simulation writes phonon_steps.root into its working directory, so this
# script simply cd's into the run directory before launching. No C++ change is
# needed to redirect the output.
#
# Usage:
#   scripts/run_sim.sh <macro> [--tag NAME] [--plots] [--event N] [--seed N]
#
#   <macro>       macro name or path; bare names are looked up in G4Macros/
#   --tag NAME    append NAME to the run directory for easier identification
#   --plots       also render the standard plots into plots/ (uses micromamba nanow)
#   --event N     event index passed to the animation scripts (default 0)
#   --seed N      inject /random/setSeeds N N+1. Without it Geant4 uses its
#                 fixed default seed and repeated runs are BIT-IDENTICAL, so
#                 spread across seeds is the only source of an error bar.
#
# Examples:
#   scripts/run_sim.sh throwProton_cuts.mac
#   scripts/run_sim.sh throwProton_batch.mac --tag lowstat --plots
#
set -euo pipefail

# ── Locations ────────────────────────────────────────────────────────────────
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PROJECT_DIR="$(dirname "$REPO_DIR")"
CONTAINER="${CONTAINER:-$PROJECT_DIR/SMSPDs/RISQTutorial.sif}"
NANOW_PY="${NANOW_PY:-$HOME/micromamba/envs/nanow/bin/python}"

# ── Arguments ────────────────────────────────────────────────────────────────
MACRO=""; TAG=""; DO_PLOTS=0; EVENT=0; SEED=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --tag)    TAG="$2";   shift 2 ;;
    --event)  EVENT="$2"; shift 2 ;;
    --seed)   SEED="$2";  shift 2 ;;
    --plots)  DO_PLOTS=1; shift ;;
    -h|--help) sed -n '2,30p' "$0"; exit 0 ;;
    -*) echo "run_sim.sh: unknown option '$1'" >&2; exit 2 ;;
    *)  if [[ -n "$MACRO" ]]; then echo "run_sim.sh: unexpected argument '$1'" >&2; exit 2; fi
        MACRO="$1"; shift ;;
  esac
done

if [[ -z "$MACRO" ]]; then
  echo "run_sim.sh: no macro given" >&2
  echo "usage: scripts/run_sim.sh <macro> [--tag NAME] [--plots] [--event N] [--seed N]" >&2
  echo "available macros:" >&2
  ls "$REPO_DIR/G4Macros" | sed 's/^/  /' >&2
  exit 2
fi

# Accept a bare macro name, with or without the .mac suffix.
if [[ ! -f "$MACRO" ]]; then
  for cand in "$REPO_DIR/G4Macros/$MACRO" "$REPO_DIR/G4Macros/$MACRO.mac"; do
    [[ -f "$cand" ]] && { MACRO="$cand"; break; }
  done
fi
[[ -f "$MACRO" ]] || { echo "run_sim.sh: macro not found: $MACRO" >&2; exit 1; }
MACRO="$(cd "$(dirname "$MACRO")" && pwd)/$(basename "$MACRO")"

[[ -f "$CONTAINER" ]] || { echo "run_sim.sh: container not found: $CONTAINER" >&2; exit 1; }
[[ -x "$REPO_DIR/build/RISQTutorial" ]] || {
  echo "run_sim.sh: build/RISQTutorial not found — build it first" >&2; exit 1; }

# ── Run directory ────────────────────────────────────────────────────────────
MACRO_NAME="$(basename "$MACRO" .mac)"
STAMP="$(date +%Y%m%d-%H%M%S)"
RUN_NAME="${STAMP}_${MACRO_NAME}${TAG:+_$TAG}"
RUN_DIR="$REPO_DIR/outputs/$RUN_NAME"
mkdir -p "$RUN_DIR/config" "$RUN_DIR/plots"

cp "$MACRO" "$RUN_DIR/config/macro.mac"

# ── Seed ─────────────────────────────────────────────────────────────────────
# Geant4 seeds its engine identically on every start unless told otherwise, so
# two runs of the same macro are bit-for-bit identical (verified 2026-08-19).
# That is good for regression tests and useless for uncertainty: repeating a run
# tells you nothing about spread. --seed N injects /random/setSeeds so a set of
# runs can differ, which is the only way to get an error bar out of this.
#
# The injected line goes after /run/initialize if there is one, else at the top.
if [[ -n "$SEED" ]]; then
  [[ "$SEED" =~ ^[0-9]+$ ]] || { echo "run_sim.sh: --seed must be a non-negative integer" >&2; exit 2; }
  awk -v s="$SEED" '
    !done && /^[[:space:]]*\/run\/initialize/ {
      print; print "/random/setSeeds " s " " s+1; done=1; next
    }
    { print }
    END { if (!done) print "/random/setSeeds " s " " s+1 }
  ' "$MACRO" > "$RUN_DIR/config/macro.mac"
  echo "run_sim.sh: seeded with /random/setSeeds $SEED $((SEED+1))"
fi

# ── Provenance: enough to reproduce or explain this run later ────────────────
{
  echo "run          : $RUN_NAME"
  echo "date         : $(date -Is)"
  echo "host         : $(hostname)"
  echo "user         : $(whoami)"
  echo "macro        : $MACRO"
  echo "container    : $CONTAINER"
  # Geometry/physics env overrides read by DetectorConstruction. Recorded here
  # because they change the simulated device without changing a tracked file.
  echo "RISQ_SIO2_LATTICE : ${RISQ_SIO2_LATTICE:-<unset, oxide lattice OFF>}"
  echo "RISQ_NUM_STRIPS   : ${RISQ_NUM_STRIPS:-<unset, 240>}"
  echo "random seed       : ${SEED:-<unset — Geant4 default, run is reproducible>}"
  echo "git commit   : $(git -C "$REPO_DIR" rev-parse HEAD 2>/dev/null || echo 'n/a')"
  echo "git branch   : $(git -C "$REPO_DIR" rev-parse --abbrev-ref HEAD 2>/dev/null || echo 'n/a')"
  if [[ -n "$(git -C "$REPO_DIR" status --porcelain 2>/dev/null)" ]]; then
    echo "git state    : DIRTY (uncommitted changes present — see diff below)"
  else
    echo "git state    : clean"
  fi
  echo
  echo "--- uncommitted diff at run time (empty if clean) ---"
  git -C "$REPO_DIR" diff HEAD 2>/dev/null || true
} > "$RUN_DIR/config/provenance.txt"

echo "run_sim.sh: running $MACRO_NAME -> outputs/$RUN_NAME"

# ── Run, from inside the run directory so the .root lands there ──────────────
set +e
apptainer exec -B "$REPO_DIR:/work" "$CONTAINER" bash -lc "
  source /etc/profile.d/geant4_g4cmp.sh 2>/dev/null
  ${RISQ_SIO2_LATTICE:+export RISQ_SIO2_LATTICE='$RISQ_SIO2_LATTICE'}
  ${RISQ_NUM_STRIPS:+export RISQ_NUM_STRIPS='$RISQ_NUM_STRIPS'}
  cd '/work/outputs/$RUN_NAME' || exit 1
  # Run the archived copy, not the original: it carries any injected seed, and
  # it lets macros live outside G4Macros/ (the old path hard-coded that dir).
  /work/build/RISQTutorial 'config/macro.mac'
" > "$RUN_DIR/config/run.log" 2>&1
RC=$?
set -e

# The "### " lines carry the geometry, cuts and limits actually in force.
grep '^###' "$RUN_DIR/config/run.log" > "$RUN_DIR/config/geometry.txt" 2>/dev/null || true

if [[ $RC -ne 0 ]]; then
  echo "run_sim.sh: simulation FAILED (exit $RC). Last lines of run.log:" >&2
  tail -20 "$RUN_DIR/config/run.log" >&2
  exit $RC
fi

if [[ -f "$RUN_DIR/phonon_steps.root" ]]; then
  echo "run_sim.sh: wrote $(du -h "$RUN_DIR/phonon_steps.root" | cut -f1) phonon_steps.root"
else
  echo "run_sim.sh: WARNING — no phonon_steps.root produced; see config/run.log" >&2
fi

# ── Plots ────────────────────────────────────────────────────────────────────
if [[ $DO_PLOTS -eq 1 ]]; then
  if [[ ! -x "$NANOW_PY" ]]; then
    echo "run_sim.sh: WARNING — nanow python not found at $NANOW_PY, skipping plots" >&2
  else
    echo "run_sim.sh: rendering plots..."
    export MPLBACKEND=Agg
    ROOT_FILE="$RUN_DIR/phonon_steps.root"
    (
      cd "$RUN_DIR/plots"
      "$NANOW_PY" "$REPO_DIR/AnalysisTools/phonon_radial_density_root.py" \
          --input "$ROOT_FILE" --output phonon_density
      # triple view: the plain XZ panel draws the 280 nm oxide 35x too thick,
      # so oxide phonons vanish into a sub-pixel line without the zoom panel.
      "$NANOW_PY" "$REPO_DIR/AnalysisTools/make_animation.py" "$ROOT_FILE" \
          --event "$EVENT" --view triple --out phonons.gif --no-desktop
      "$NANOW_PY" "$REPO_DIR/AnalysisTools/plot_geometry.py" \
          --run "$RUN_DIR" --out geometry.png
      # Arrival-time / collection-efficiency summary. Only meaningful when the
      # run actually collected phonons; it says so and exits otherwise.
      "$NANOW_PY" "$REPO_DIR/AnalysisTools/phonon_arrival_time.py" \
          --run "$RUN_DIR" --output phonon \
          | tee "$RUN_DIR/config/efficiency.txt" || true
    ) >> "$RUN_DIR/config/run.log" 2>&1 \
      || echo "run_sim.sh: WARNING — plotting failed, see config/run.log" >&2
    echo "run_sim.sh: plots in outputs/$RUN_NAME/plots/"
  fi
fi

echo "run_sim.sh: done -> outputs/$RUN_NAME"
