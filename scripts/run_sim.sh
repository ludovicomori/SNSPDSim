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
#   scripts/run_sim.sh <macro> [--tag NAME] [--plots] [--gif] [--event N]
#                              [--seed N] [--beamon N]
#
#   <macro>       macro name or path; bare names are looked up in G4Macros/
#   --tag NAME    append NAME to the run directory for easier identification
#   --plots       also render the standard plots into plots/ (uses micromamba nanow)
#                 density + geometry + efficiency.txt. Does NOT render the GIF.
#   --gif         additionally render phonons.gif. SLOW: make_animation.py loads
#                 the whole ntuple at once, ~10 min on a 400 MB 120 GeV run.
#                 Implies --plots. Env equivalent: RISQ_PLOT_GIF=1.
#   --event N     event index passed to the animation scripts (default 0)
#   --seed N      inject /random/setSeeds N N+1. Without it Geant4 uses its
#                 fixed default seed and repeated runs are BIT-IDENTICAL, so
#                 spread across seeds is the only source of an error bar.
#   --beamon N    override the macro's /run/beamOn count, in the ARCHIVED copy
#                 only. Used by scan_local.sh to put one event in each job.
#
# THIS SCRIPT APPLIES THE NOMINAL CONFIGURATION BY DEFAULT (see the block below):
# oxide lattice on, fused silica, 4 us window, 500 bounces, PAI on protons,
# minGenParticles 3, one proton. A
# bare invocation is therefore the nominal run. Override any single knob on the
# command line to scan it; RISQ_NOMINAL=0 disables the block entirely.
#
# Env:
#   RISQ_OUTPUT_ROOT   where run directories are created (default: outputs/).
#                      Bound into the container as /out, so /ceph works.
#   RISQ_NOMINAL=0     do not apply the nominal defaults.
#   RISQ_KEEP_ONLY_INJECTIONS=1  campaign mode: keep injections.parquet, delete the ROOT ntuple and hits file.
#   RISQ_BUILD_DIR     build directory holding the binary, relative to the repo
#                      (default: build). Lets a changed geometry run from its own
#                      build while another run still uses build/.
#                      Default build-env-v2 with the env-v2 image (below).
#   CONTAINER          image the simulation runs in (default: ../SMSPDs/RISQTutorial.sif,
#                      the old image: Geant4 11.2.2 + G4CMP V10-03-00). Any other image
#                      whose name contains "smspd-env-v2" selects the env-v2 mode
#                      (Geant4 11.4.3 + G4CMP V10-07-01, containers/smspd-env-v2.def):
#                        - default RISQ_BUILD_DIR=build-env-v2 (scripts/build_env_v2.sh);
#                        - lattice tree CrystalMaps-g4cmp107/ (oxide WITHOUT charge keys),
#                          passed to G4CMP as a /work/... path inside the bound repo;
#                        - parquet/plots step run with the image's analysis python;
#                        - provenance also records the image .sha256 and `ldd | grep g4cmp`.
#   RISQ_IMAGE_KIND    old | env-v2: override the detection from the image name (use it
#                      when the image is a sandbox directory or has another name).
#   RISQ_ALLOW_OXIDE_CHARGE_KEYS=1  env-v2 only: accept an oxide lattice that still has
#                      charge keys (the guide's B6 arm N1). Recorded in provenance.
#   APPTAINER          apptainer executable (default: apptainer).
#   RISQ_APPTAINER_ARGS  extra words for every `apptainer exec`, e.g. "--no-home".
#
# Examples:
#   scripts/run_sim.sh throwProton_collect_pai.mac --plots --tag nominal
#   RISQ_MAX_TRACK_TIME_NS=8000 scripts/run_sim.sh throwProton_collect_pai.mac \
#       --plots --tag t8000
#
set -euo pipefail

# ── Locations ────────────────────────────────────────────────────────────────
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PROJECT_DIR="$(dirname "$REPO_DIR")"
CONTAINER="${CONTAINER:-$PROJECT_DIR/SMSPDs/RISQTutorial.sif}"
NANOW_PY="${NANOW_PY:-${HOME:-}/micromamba/envs/nanow/bin/python}"
APPTAINER="${APPTAINER:-apptainer}"
# Word-split on purpose: "--no-home -B /cvmfs" becomes three words.
# shellcheck disable=SC2206
APPT_ARGS=(${RISQ_APPTAINER_ARGS:-})

# Which image family. Builds made in one must run in the same one (def %help), and the
# two need different lattice trees (see the preflight), so everything below keys on it.
if [[ -z "${RISQ_IMAGE_KIND:-}" ]]; then
  case "$(basename "$CONTAINER")" in
    *smspd-env-v2*) RISQ_IMAGE_KIND=env-v2 ;;
    *)              RISQ_IMAGE_KIND=old ;;
  esac
fi
case "$RISQ_IMAGE_KIND" in
  old|env-v2) ;;
  *) echo "run_sim.sh: RISQ_IMAGE_KIND must be 'old' or 'env-v2' (got '$RISQ_IMAGE_KIND')" >&2; exit 2 ;;
esac
# Lattice tree the nominal block selects. The env-v2 tree differs only in the oxide:
# no charge keys, because G4CMP >= V10-04-01 makes no e/h pairs in a lattice without
# bandgap/pairEnergy (G4CMP-601/654; guide Part B5), which is the intended physics.
if [[ "$RISQ_IMAGE_KIND" == env-v2 ]]; then
  DEFAULT_LATTICEDATA="$REPO_DIR/CrystalMaps-g4cmp107"
else
  DEFAULT_LATTICEDATA="$REPO_DIR/CrystalMaps"
fi

# ── Arguments ────────────────────────────────────────────────────────────────
# DO_GIF defaults OFF as of 2026-09-08. make_animation.py loads the WHOLE ntuple
# into numpy in one go (make_animation.py:70-71) and then makes 80 full passes
# over it, one per frame, so on a 120 GeV run (~400 MB for a single proton) it
# takes 10+ minutes — far longer than the simulation itself. Opt in with --gif,
# or RISQ_PLOT_GIF=1.
MACRO=""; TAG=""; DO_PLOTS=0; EVENT=0; SEED=""; NEVENTS=""; BEAMXY=""
DO_GIF="${RISQ_PLOT_GIF:-0}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --tag)    TAG="$2";   shift 2 ;;
    --event)  EVENT="$2"; shift 2 ;;
    --seed)   SEED="$2";  shift 2 ;;
    --beamon) NEVENTS="$2"; shift 2 ;;
    --beam-xy) BEAMXY="$2"; shift 2 ;;
    --plots)  DO_PLOTS=1; shift ;;
    --gif)    DO_PLOTS=1; DO_GIF=1; shift ;;
    --no-gif) DO_GIF=0; shift ;;
    -h|--help) awk 'NR > 1 && /^set -euo/ {exit} NR > 1' "$0"; exit 0 ;;
    -*) echo "run_sim.sh: unknown option '$1'" >&2; exit 2 ;;
    *)  if [[ -n "$MACRO" ]]; then echo "run_sim.sh: unexpected argument '$1'" >&2; exit 2; fi
        MACRO="$1"; shift ;;
  esac
done

if [[ -z "$MACRO" ]]; then
  echo "run_sim.sh: no macro given" >&2
  echo "usage: scripts/run_sim.sh <macro> [--tag NAME] [--plots] [--gif] [--event N] [--seed N]" >&2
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

if [[ "$RISQ_IMAGE_KIND" == old ]]; then
  [[ -f "$CONTAINER" ]] || { echo "run_sim.sh: container not found: $CONTAINER" >&2; exit 1; }
  BUILD_DIR="${RISQ_BUILD_DIR:-build}"
else
  # -e, not -f: the env-v2 image may also be a sandbox directory (e.g. unpacked on CVMFS).
  [[ -e "$CONTAINER" ]] || { echo "run_sim.sh: container not found: $CONTAINER" >&2; exit 1; }
  BUILD_DIR="${RISQ_BUILD_DIR:-build-env-v2}"
fi
[[ "$BUILD_DIR" != /* && "$BUILD_DIR" != *..* ]] || {
  echo "run_sim.sh: RISQ_BUILD_DIR must be a path inside the repo, e.g. build-merged" >&2; exit 2; }
[[ -x "$REPO_DIR/$BUILD_DIR/RISQTutorial" ]] || {
  echo "run_sim.sh: $BUILD_DIR/RISQTutorial not found — build it first" >&2; exit 1; }
# A binary only runs in the image it was built in (different G4CMP, Geant4, compiler).
# The CMakeCache names the G4CMP it was configured against; refuse a mismatch.
_cache="$REPO_DIR/$BUILD_DIR/CMakeCache.txt"
if [[ "$RISQ_IMAGE_KIND" == env-v2 ]]; then
  grep -q '/opt/G4CMP-V10-07-01' "$_cache" 2>/dev/null || {
    echo "run_sim.sh: $BUILD_DIR was not configured against /opt/G4CMP-V10-07-01 (the env-v2 image)." >&2
    echo "  Build it with scripts/build_env_v2.sh, or set RISQ_BUILD_DIR to such a build." >&2; exit 1; }
elif grep -q '/opt/G4CMP-V10-07-01' "$_cache" 2>/dev/null; then
  echo "run_sim.sh: $BUILD_DIR was built in the env-v2 image; it cannot run in $CONTAINER." >&2
  echo "  Set CONTAINER to the env-v2 image, or use an old-image build (e.g. build-4p7)." >&2; exit 1
fi

# ── The nominal configuration ────────────────────────────────────────────────
# These six knobs ARE the current nominal (README, "The current nominal run").
# They live here rather than in a macro because a macro cannot set them: PAI is
# read by G4EmPenelopePhysics::ConstructProcess() before /run/initialize, and
# the rest are read straight from the environment by DetectorConstruction. They
# live here rather than in C++ so that changing one needs no rebuild and so that
# config/provenance.txt records the value that was actually used.
#
# Setting any of them explicitly overrides the default, which is how a scan is
# run — one axis at a time:
#   RISQ_MAX_TRACK_TIME_NS=8000 scripts/run_sim.sh <macro> --plots --tag t8000
#
# RISQ_NOMINAL=0 disables the whole block, for sandbox macros that predate this
# configuration and should run at bare G4CMP defaults.
if [[ "${RISQ_NOMINAL:-1}" != "0" ]]; then
  : "${RISQ_SIO2_LATTICE:=1}"
  : "${G4LATTICEDATA:=$DEFAULT_LATTICEDATA}"
  : "${RISQ_MAX_TRACK_TIME_NS:=4000}"
  : "${G4CMP_PHON_BOUNCES:=500}"
  : "${RISQ_PAI:=pai_photon}"
  : "${RISQ_PAI_PARTICLES:=proton}"
  # 3, not G4CMP's 10 (decided 2026-09-15, after run D3). Per-interaction phonon
  # floor: fewer, heavier phonons at unchanged weighted energy. =1 was validated
  # against 10 on 2026-09-11 (docs/TODO.md); 3 sits between the two.
  : "${G4CMP_MIN_GENPARTICLES:=3}"
  export RISQ_SIO2_LATTICE G4LATTICEDATA RISQ_MAX_TRACK_TIME_NS \
         G4CMP_PHON_BOUNCES RISQ_PAI RISQ_PAI_PARTICLES G4CMP_MIN_GENPARTICLES

  # ONE proton per run by default (decided 2026-09-14). The 8-seed scans of
  # C1, C2 showed per-proton efficiencies within ~0.2 points of each other, so
  # a single proton is a good enough point for exploration, and it costs ~40 min
  # instead of ~3.5 h for the macro's own /run/beamOn 5. The macro file still
  # says 5; this rewrites only the archived copy. --beamon N overrides, and
  # scan_local.sh is still the tool when an error bar is needed.
  if [[ -z "$NEVENTS" ]]; then NEVENTS=1; fi
fi

# ── env-v2: where the lattice tree is, on the host and inside the image ──────
# The old image relies on $HOME being bound by default, so a host path under the repo
# also resolves inside it. The env-v2 image must not depend on that (another site may
# keep the repo outside $HOME, or run with --no-home), so the tree is handed to G4CMP
# as a path under /work, the bound repo. LAT_HOST is the same tree seen from the host,
# for the preflight and the provenance. A tree outside the repo is bound at its own path.
LAT_HOST="${G4LATTICEDATA:-}"
EXTRA_BINDS=()
if [[ "$RISQ_IMAGE_KIND" == env-v2 && -n "${G4LATTICEDATA:-}" ]]; then
  case "$G4LATTICEDATA" in
    /work/*)         LAT_HOST="$REPO_DIR/${G4LATTICEDATA#/work/}" ;;
    "$REPO_DIR"/*)   LAT_HOST="$G4LATTICEDATA"; G4LATTICEDATA="/work/${G4LATTICEDATA#"$REPO_DIR"/}" ;;
    "$REPO_DIR")     LAT_HOST="$G4LATTICEDATA"; G4LATTICEDATA=/work ;;
    /*)              LAT_HOST="$G4LATTICEDATA"; EXTRA_BINDS=(-B "$G4LATTICEDATA") ;;
    *) echo "run_sim.sh: G4LATTICEDATA must be an absolute path (got '$G4LATTICEDATA')" >&2; exit 2 ;;
  esac
  [[ -d "$LAT_HOST" ]] || { echo "run_sim.sh: lattice tree not found: $LAT_HOST" >&2; exit 1; }
  export G4LATTICEDATA
fi

# Preflight: charge production with an oxide lattice used to die inside G4CMP
# with std::bad_alloc. FIXED 2026-09-17 -- the cause was that
# CrystalMaps/SiO2_amorph/config.txt declared no bandgap/pairEnergy, so G4CMP
# divided by a zero pair energy (see CLAUDE.md, "Gotchas"). Those keywords are
# now declared, charges run clean, and e/h production is part of the nominal
# configuration. This check is therefore no longer a refusal: it only verifies
# that the lattice the run will load can actually support charges.
#
# NB the old test was `grep 'produceCharges[[:space:]]\+0'`, which also matched
# "0.0001" and so never caught fractional values anyway.
#
# This check is for the OLD image only (G4CMP V10-03-00, which crashes without
# those keys). The env-v2 image (G4CMP V10-07-01) has the opposite requirement,
# checked in the block after this one.
if [[ "$RISQ_IMAGE_KIND" == old ]] && [[ "${RISQ_SIO2_LATTICE:-0}" != "0" ]] \
   && ! grep -q 'produceCharges[[:space:]]\+0[[:space:]]*$' "$MACRO"; then
  # Three independent requirements, each with its own failure mode:
  #   bandgap + pairEnergy  missing -> divide by zero -> std::bad_alloc
  #   valleyDir             missing -> zero valleys -> every event that makes a
  #                                    carrier in the oxide is ABORTED
  #                                    (G4Exception DrfitTrackInfo001)
  #   ivEnergy              missing -> empty-vector dereference in the
  #                                    intervalley rate -> the JOB dies with
  #                                    SIGSEGV (exit 139), no error text.
  #                                    docs/state.md §3.
  _ox="${G4LATTICEDATA:-}/SiO2_amorph/config.txt"
  _miss=""
  for _k in bandgap pairEnergy valleyDir ivEnergy; do
    grep -q "^${_k}" "$_ox" 2>/dev/null || _miss="$_miss $_k"
  done
  if [[ -z "$_miss" ]]; then
    echo "run_sim.sh: charges ENABLED with the oxide lattice; $(basename "$_ox")" \
         "declares bandgap, pairEnergy, valleyDir and ivEnergy."
  else
    echo "run_sim.sh: REFUSING — charges are enabled with RISQ_SIO2_LATTICE=$RISQ_SIO2_LATTICE," >&2
    echo "  but the oxide lattice config is missing:$_miss" >&2
    echo "    $_ox" >&2
    echo "  Missing bandgap/pairEnergy -> std::bad_alloc; missing valleyDir ->" >&2
    echo "  aborted events as soon as a deposit in the oxide creates a carrier;" >&2
    echo "  missing ivEnergy -> the job dies with SIGSEGV (exit 139), no error text." >&2
    echo "  Fix: declare them, set produceCharges 0, or RISQ_SIO2_LATTICE=0." >&2
    exit 2
  fi
fi

# env-v2 preflight: the oxide lattice must declare NO charge keys. G4CMP >= V10-04-01
# guards a lattice without bandgap/pairEnergy (G4CMP-601/633/636): it makes no e/h
# pairs there and the deposit becomes local phonons, which is the intended physics for
# a glass at 1 K (docs/reports/2026-11-29_g4cmp_oxide_charges_community.md). The keys in
# CrystalMaps/SiO2_amorph/config.txt were placeholders that only kept V10-03-00 alive;
# with V10-07-01 they would create carriers in the oxide with hacked masses and l0.
# A partial set is worse: hmass/emass without l0 is Fatal Lattice010 (guide B5).
# Applies whatever produceCharges says: with charges off the keys are inert, but a
# production config should not depend on that. RISQ_ALLOW_OXIDE_CHARGE_KEYS=1 accepts
# them anyway (the guide's regression arm N1: new G4CMP, old oxide config).
OX_CHARGE_KEYS="bandgap pairEnergy fanoFactor epsilon l0_e l0_h hmass emass valleyDir ivEnergy"
if [[ "$RISQ_IMAGE_KIND" == env-v2 && "${RISQ_SIO2_LATTICE:-0}" != "0" ]]; then
  if [[ -z "$LAT_HOST" ]]; then
    echo "run_sim.sh: G4LATTICEDATA unset: the oxide lattice comes from the image's upstream tree;" \
         "no charge-key check possible." >&2
  else
    _ox="$LAT_HOST/SiO2_amorph/config.txt"
    [[ -f "$_ox" ]] || { echo "run_sim.sh: oxide lattice config not found: $_ox" >&2; exit 1; }
    _have=""
    for _k in $OX_CHARGE_KEYS; do
      grep -q "^[[:space:]]*${_k}[[:space:]]" "$_ox" && _have="$_have $_k"
    done
    # The g4cmp107 tree must stay the live oxide config minus the charge keys. It is a
    # copy (not generated), so warn if the phonon/elastic lines have drifted apart.
    _live="$REPO_DIR/CrystalMaps/SiO2_amorph/config.txt"
    if [[ -z "$_have" && "$_ox" == "$REPO_DIR/CrystalMaps-g4cmp107/SiO2_amorph/config.txt" && -f "$_live" ]]; then
      _keys_re="^($(echo $OX_CHARGE_KEYS | tr ' ' '|'))\$"
      _strip() { sed -e 's/#.*//' -e 's/[[:space:]]\+/ /g' -e 's/^ //' -e 's/ $//' "$1" | grep -v '^$' \
                   | awk -v re="$_keys_re" '{ if ($1 !~ re) print }'; }
      if ! diff -q <(_strip "$_live") <(_strip "$_ox") >/dev/null; then
        echo "run_sim.sh: WARNING — CrystalMaps-g4cmp107/SiO2_amorph differs from CrystalMaps/SiO2_amorph" \
             "in more than the charge keys; re-sync it (diff the two files)." >&2
      fi
    fi
    if [[ -z "$_have" ]]; then
      echo "run_sim.sh: env-v2 image; oxide lattice $(basename "$(dirname "$(dirname "$_ox")")")/SiO2_amorph" \
           "declares no charge keys: oxide deposits become local phonons (G4CMP >= V10-04-01)."
    elif [[ "${RISQ_ALLOW_OXIDE_CHARGE_KEYS:-0}" == "1" ]]; then
      echo "run_sim.sh: WARNING — oxide lattice declares charge keys:$_have;" \
           "accepted because RISQ_ALLOW_OXIDE_CHARGE_KEYS=1." >&2
    else
      echo "run_sim.sh: REFUSING — env-v2 image (G4CMP V10-07-01) with an oxide lattice that declares" >&2
      echo "  charge keys:$_have" >&2
      echo "    $_ox" >&2
      echo "  Those were placeholders for G4CMP V10-03-00 only. Use the CrystalMaps-g4cmp107 tree" >&2
      echo "  (the default in this mode), or RISQ_ALLOW_OXIDE_CHARGE_KEYS=1 for a deliberate comparison." >&2
      exit 2
    fi
  fi
fi

# ── Run directory ────────────────────────────────────────────────────────────
# $RISQ_OUTPUT_ROOT relocates the whole run directory. Two uses:
#   - scan_local.sh points it at one per-scan directory, so a scan's jobs stay
#     together instead of scattering N siblings through outputs/;
#   - /ceph/cms/store/user/<user> has 5.7 PB free against ~900 GB on the home
#     share, which sits at ~98%.
# NB /ceph is NOT visible inside the container unless it is bound, so the run
# below binds the output root explicitly as /out (verified 2026-09-11: without
# a bind, `ls /ceph` inside the container is "No such file or directory").
OUT_ROOT="${RISQ_OUTPUT_ROOT:-$REPO_DIR/outputs}"
mkdir -p "$OUT_ROOT" 2>/dev/null || true
[[ -d "$OUT_ROOT" && -w "$OUT_ROOT" ]] || {
  echo "run_sim.sh: output root not writable: $OUT_ROOT" >&2; exit 1; }
OUT_ROOT="$(cd "$OUT_ROOT" && pwd)"

MACRO_NAME="$(basename "$MACRO" .mac)"
STAMP="$(date +%Y%m%d-%H%M%S)"
RUN_NAME="${STAMP}_${MACRO_NAME}${TAG:+_$TAG}"
RUN_DIR="$OUT_ROOT/$RUN_NAME"
mkdir -p "$RUN_DIR/config" "$RUN_DIR/plots"

# ── Archived macro, with --seed / --beamon injected ──────────────────────────
# The run executes config/macro.mac, NOT the tracked macro, so both injections
# are recorded in the run directory and the file in G4Macros/ is never touched.
#
# --seed: Geant4 seeds its engine identically on every start unless told
# otherwise, so two runs of the same macro are bit-for-bit identical (verified
# 2026-08-19). That is good for regression tests and useless for uncertainty:
# repeating a run tells you nothing about spread. --seed N injects
# /random/setSeeds so a set of runs can differ, which is the only way to get an
# error bar out of this. The line goes after /run/initialize if there is one.
#
# --beamon: the macros hard-code /run/beamOn 5, and Geant4 MT is not available
# here (docs/scaleup.md §2), so those 5 events run strictly sequentially inside
# one process — which is why a reference point costs ~3.5 h. Overriding the
# count is what lets scan_local.sh spread events across processes instead.
[[ -z "$SEED"    || "$SEED"    =~ ^[0-9]+$ ]] || {
  echo "run_sim.sh: --seed must be a non-negative integer" >&2; exit 2; }
[[ -z "$NEVENTS" || "$NEVENTS" =~ ^[1-9][0-9]*$ ]] || {
  echo "run_sim.sh: --beamon must be a positive integer" >&2; exit 2; }

# --beam-xy X,Y (micrometres): move the pencil beam transversely by rewriting the
# x and y of /gps/pos/centre, keeping the macro's own z and unit. Needed because
# the impact point is the scan variable. 4.7 nm device (31 strips, 1 um wide, 4 um pitch): the default (0,0) is
# the centre of strip 15; the wire edge is y = +0.5 um and the gap centre y = +2 um. (On the old 3 nm geometry,
# (0,0) was a gap and strip 120 sat at y = +1.875 um.)
BEAM_X_UM=""; BEAM_Y_UM=""
if [[ -n "$BEAMXY" ]]; then
  [[ "$BEAMXY" =~ ^(-?[0-9]*\.?[0-9]+),(-?[0-9]*\.?[0-9]+)$ ]] || {
    echo "run_sim.sh: --beam-xy wants X,Y in micrometres, e.g. 0,2" >&2; exit 2; }
  BEAM_X_UM="${BASH_REMATCH[1]}"; BEAM_Y_UM="${BASH_REMATCH[2]}"
  grep -q '^[[:space:]]*/gps/pos/centre' "$MACRO" || {
    echo "run_sim.sh: --beam-xy given but $(basename "$MACRO") has no /gps/pos/centre line" >&2; exit 2; }
fi

awk -v s="$SEED" -v nev="$NEVENTS" -v bx="$BEAM_X_UM" -v by="$BEAM_Y_UM" '
  nev != "" && /^[[:space:]]*\/run\/beamOn/ {
    print "/run/beamOn " nev; sawbeam=1; next
  }
  bx != "" && /^[[:space:]]*\/gps\/pos\/centre/ {
    # fields: /gps/pos/centre x y z unit [comment...]
    u = $5; f = (u == "mm") ? 1e-3 : (u == "um") ? 1 : (u == "cm") ? 1e-4 : (u == "nm") ? 1e3 : -1
    if (f < 0) { print "BEAMXY_BAD_UNIT " u > "/dev/stderr"; exit 3 }
    printf "/gps/pos/centre %.9g %.9g %s %s   # --beam-xy %s,%s um (was %s %s)\n", bx*f, by*f, $4, u, bx, by, $2, $3
    next
  }
  s != "" && !seeded && /^[[:space:]]*\/run\/initialize/ {
    print; print "/random/setSeeds " s " " s+1; seeded=1; next
  }
  { print }
  END {
    if (s   != "" && !seeded)  print "/random/setSeeds " s " " s+1
    if (nev != "" && !sawbeam) print "/run/beamOn " nev
  }
' "$MACRO" > "$RUN_DIR/config/macro.mac"

[[ -n "$SEED"    ]] && echo "run_sim.sh: seeded with /random/setSeeds $SEED $((SEED+1))"
[[ -n "$NEVENTS" ]] && echo "run_sim.sh: event count overridden to /run/beamOn $NEVENTS"
[[ -n "$BEAMXY"  ]] && echo "run_sim.sh: beam moved to x=${BEAM_X_UM} um, y=${BEAM_Y_UM} um ($(grep '/gps/pos/centre' "$RUN_DIR/config/macro.mac"))"

# ── Phonon downsampling ─────────────────────────────────────────────────────
# G4CMP's own default for G4CMP_MAKE_PHONONS is 1.0 — EVERY phonon is tracked,
# ~10^4x more than we ever want, which fills the disk and runs for hours. The
# macros used to pin this with /g4cmp/producePhonons; now that the macro line is
# commented out, this default is the only thing standing between a stray run and
# a multi-TB step file. Do not remove it.
#
# Note the floor: G4CMPEnergyPartition.cc:585 forces every interaction with more
# than $G4CMP_MIN_GENPARTICLES (default 10) true phonons to emit at least 10, so
# the tracked count asymptotes to 10 x (number of interactions) no matter how
# small this gets.
#
# MEASURED CROSSOVER IS 5e-4 (docs/run-notes.md, "Downsampling"): our ~1.25 keV
# deposits give nPhononsTrue ~ 2e4, so at 1e-4 we are ALREADY saturated and
# 1e-4, 1e-6 and 1e-8 all produce the same run. Lowering this buys nothing.
# The real cost axis is the interaction count (PAI raises it ~3.5x) and, if you
# need runs to be cheaper, $G4CMP_MIN_GENPARTICLES=1 (10 -> 1 cut steps 8.8x at
# unchanged weighted energy). For numbers that get quoted, run-notes recommends
# 1e-3 or higher: at 1e-4 the max weight is ~1e4, i.e. poor effective statistics.
# NB /g4cmp/minParticles is accepted but inert -- it is cached during
# /run/initialize, so only the environment variable works.
export G4CMP_MAKE_PHONONS="${G4CMP_MAKE_PHONONS:-1e-4}"

# Ntuple verbosity. "reduced" (default) writes one row at each track's birth and
# one at its death, plus an nBounces column; "full" writes every step, which is
# what produced the 15 GB files. The efficiency/arrival analysis needs only the
# reduced rows. The phonon_density_* plots and make_animation.py need full --
# run_sim.sh skips them below when the mode is reduced, rather than drawing a
# plot of birth and death points and passing it off as a density.
export RISQ_NTUPLE_MODE="${RISQ_NTUPLE_MODE:-reduced}"

# ── env-v2: image identity and the G4CMP the binary actually loads ───────────
# One exec, before the run: it also proves the image is the env-v2 one (/opt/G4CMP-V10-07-01).
if [[ "$RISQ_IMAGE_KIND" == env-v2 ]]; then
  IMG_SHA="$(cat "$CONTAINER.sha256" 2>/dev/null || echo "<no $CONTAINER.sha256>")"
  IMG_LDD="$("$APPTAINER" exec ${APPT_ARGS[@]+"${APPT_ARGS[@]}"} -B "$REPO_DIR:/work" "$CONTAINER" bash -c "
    source /etc/profile.d/geant4_g4cmp.sh 2>/dev/null
    test -d /opt/G4CMP-V10-07-01 || { echo 'NO /opt/G4CMP-V10-07-01 IN IMAGE'; exit 3; }
    ldd '/work/$BUILD_DIR/RISQTutorial' | grep -i g4cmp" 2>&1)" || {
    echo "run_sim.sh: env-v2 image check failed for $CONTAINER:" >&2
    echo "$IMG_LDD" | sed 's/^/  /' >&2; exit 1; }
  if grep -qi 'not found' <<<"$IMG_LDD" || ! grep -q '/opt/G4CMP-V10-07-01/lib/libG4cmp' <<<"$IMG_LDD"; then
    echo "run_sim.sh: $BUILD_DIR/RISQTutorial does not load /opt/G4CMP-V10-07-01/lib/libG4cmp.so:" >&2
    echo "$IMG_LDD" | sed 's/^/  /' >&2; exit 1
  fi
fi

# ── Provenance: enough to reproduce or explain this run later ────────────────
{
  echo "run          : $RUN_NAME"
  echo "date         : $(date -Is)"
  echo "host         : $(hostname)"
  echo "user         : $(whoami)"
  echo "macro        : $MACRO"
  echo "container    : $CONTAINER"
  if [[ "$RISQ_IMAGE_KIND" == env-v2 ]]; then
    echo "image kind   : env-v2 (Geant4 11.4.3 + G4CMP g4cmp-V10-07-01)"
    echo "image sha256 : $IMG_SHA"
    echo "$IMG_LDD" | sed 's/^/ldd g4cmp    : /'
    echo "G4LATTICEDATA (host) : $LAT_HOST"
    echo "RISQ_ALLOW_OXIDE_CHARGE_KEYS : ${RISQ_ALLOW_OXIDE_CHARGE_KEYS:-<unset, 0>}"
    echo "analysis python : $CONTAINER:/opt/conda/envs/analysis/bin/python"
  fi
  # Geometry/physics env overrides read by DetectorConstruction. Recorded here
  # because they change the simulated device without changing a tracked file.
  echo "RISQ_SIO2_LATTICE : ${RISQ_SIO2_LATTICE:-<unset, oxide lattice OFF>}"
  echo "RISQ_NUM_STRIPS   : ${RISQ_NUM_STRIPS:-<unset, 31>}"
  echo "RISQ_SIO2_MAX_STEP_NM : ${RISQ_SIO2_MAX_STEP_NM:-<unset, 14>}"
  echo "build dir         : $BUILD_DIR"
  # Which CrystalMaps tree the lattices were read from. This selects the actual
  # crystal (e.g. container SiO2_alpha is rhombohedral alpha-quartz, a local
  # tree may hold an isotropic fused-silica variant), so a run is not
  # reproducible without it.
  echo "G4LATTICEDATA     : ${G4LATTICEDATA:-<unset, container profile default>}"
  # Wire collection knobs. filmAbsorption defaults to 0.0, which means the
  # sensor absorbs NOTHING and no phonon is ever collected — a run left at the
  # default measures transport only, not collection.
  echo "RISQ_FILM_ABSORPTION : ${RISQ_FILM_ABSORPTION:-<unset, 0.0 — NOTHING COLLECTED>}"
  echo "RISQ_WIRE_REFLPROB   : ${RISQ_WIRE_REFLPROB:-<unset, 1.0>}"
  # PAI ionisation. Changes the EM model, so a run is not reproducible without
  # it. NB the macro may also set /g4cmp/paiMode; that must precede
  # /run/initialize, and config/macro.mac records it either way.
  # Time cut and bounce cap — both scan axes, both change the physics.
  echo "RISQ_MAX_TRACK_TIME_NS : ${RISQ_MAX_TRACK_TIME_NS:-<unset, 1000>}"
  echo "G4CMP_PHON_BOUNCES   : ${G4CMP_PHON_BOUNCES:-<unset, 100>}"
  # Effective value, not the caller's — run_sim.sh defaults this above, and a
  # /g4cmp/producePhonons line left uncommented in the macro would override it.
  echo "G4CMP_MAKE_PHONONS   : $G4CMP_MAKE_PHONONS"
  echo "G4CMP_MIN_GENPARTICLES : ${G4CMP_MIN_GENPARTICLES:-<unset, 10>}"
  echo "RISQ_NTUPLE_MODE     : $RISQ_NTUPLE_MODE"
  echo "RISQ_PAI             : ${RISQ_PAI:-<unset, off>}"
  echo "RISQ_PAI_PARTICLES   : ${RISQ_PAI_PARTICLES:-<unset, all>}"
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

# Show a repo-relative path when the run lives under the repo, an absolute
# one when $RISQ_OUTPUT_ROOT has moved it elsewhere (a scan dir, /ceph).
DISPLAY_DIR="${RUN_DIR#"$REPO_DIR"/}"
# Say out loud what the run is configured as. The knobs are invisible in the
# command line once they are defaults, and a silently-nominal run that the
# caller believed was something else is the expensive kind of mistake.
if [[ "${RISQ_NOMINAL:-1}" != "0" ]]; then
  echo "run_sim.sh: config NOMINAL — oxide lattice=$RISQ_SIO2_LATTICE," \
       "t_cut=${RISQ_MAX_TRACK_TIME_NS}ns, bounces=$G4CMP_PHON_BOUNCES," \
       "PAI=$RISQ_PAI/$RISQ_PAI_PARTICLES, lattice=$(basename "$G4LATTICEDATA")," \
       "events=$NEVENTS, minGenParticles=${G4CMP_MIN_GENPARTICLES:-10}"
else
  echo "run_sim.sh: config RISQ_NOMINAL=0 — no nominal defaults applied"
fi
echo "run_sim.sh: running $MACRO_NAME -> $DISPLAY_DIR"

# ── Run, from inside the run directory so the .root lands there ──────────────
set +e
"$APPTAINER" exec ${APPT_ARGS[@]+"${APPT_ARGS[@]}"} -B "$REPO_DIR:/work" -B "$OUT_ROOT:/out" \
    ${EXTRA_BINDS[@]+"${EXTRA_BINDS[@]}"} "$CONTAINER" bash -lc "
  source /etc/profile.d/geant4_g4cmp.sh 2>/dev/null
  ${RISQ_SIO2_LATTICE:+export RISQ_SIO2_LATTICE='$RISQ_SIO2_LATTICE'}
  ${RISQ_NUM_STRIPS:+export RISQ_NUM_STRIPS='$RISQ_NUM_STRIPS'}
  ${RISQ_SIO2_MAX_STEP_NM:+export RISQ_SIO2_MAX_STEP_NM='$RISQ_SIO2_MAX_STEP_NM'}
  # Must come AFTER the profile above, which sets G4LATTICEDATA itself.
  ${G4LATTICEDATA:+export G4LATTICEDATA='$G4LATTICEDATA'}
  ${RISQ_FILM_ABSORPTION:+export RISQ_FILM_ABSORPTION='$RISQ_FILM_ABSORPTION'}
  ${RISQ_MAX_TRACK_TIME_NS:+export RISQ_MAX_TRACK_TIME_NS='$RISQ_MAX_TRACK_TIME_NS'}
  ${G4CMP_PHON_BOUNCES:+export G4CMP_PHON_BOUNCES='$G4CMP_PHON_BOUNCES'}
  export G4CMP_MAKE_PHONONS='$G4CMP_MAKE_PHONONS'
  export RISQ_NTUPLE_MODE='$RISQ_NTUPLE_MODE'
  ${G4CMP_MIN_GENPARTICLES:+export G4CMP_MIN_GENPARTICLES='$G4CMP_MIN_GENPARTICLES'}
  ${RISQ_PAI:+export RISQ_PAI='$RISQ_PAI'}
  ${RISQ_PAI_PARTICLES:+export RISQ_PAI_PARTICLES='$RISQ_PAI_PARTICLES'}
  ${RISQ_WIRE_REFLPROB:+export RISQ_WIRE_REFLPROB='$RISQ_WIRE_REFLPROB'}
  cd '/out/$RUN_NAME' || exit 1
  # Run the archived copy, not the original: it carries any injected seed, and
  # it lets macros live outside G4Macros/ (the old path hard-coded that dir).
  '/work/$BUILD_DIR/RISQTutorial' 'config/macro.mac'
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

# ── Analysis python ─────────────────────────────────────────────────────────
# Old image: the host nanow env, as always. env-v2: the image's own analysis env (uproot,
# pandas, pyarrow, matplotlib, mplhep), with the repo and the output root bound at their
# host paths, so every path below (and any path a script records) is the same inside.
ana_py() {
  if [[ "$RISQ_IMAGE_KIND" == old ]]; then
    "$NANOW_PY" "$@"
  else
    env -u PYTHONPATH -u PYTHONHOME "$APPTAINER" exec ${APPT_ARGS[@]+"${APPT_ARGS[@]}"} -B "$REPO_DIR" -B "$OUT_ROOT" --pwd "$PWD" \
        "$CONTAINER" /opt/conda/envs/analysis/bin/python "$@"
  fi
}
if [[ "$RISQ_IMAGE_KIND" == old ]]; then ANA_OK=0; [[ -x "$NANOW_PY" ]] && ANA_OK=1; else ANA_OK=1; fi

# ── Plots ────────────────────────────────────────────────────────────────────
if [[ $DO_PLOTS -eq 1 ]]; then
  if [[ $ANA_OK -ne 1 ]]; then
    echo "run_sim.sh: WARNING — nanow python not found at $NANOW_PY, skipping plots" >&2
  else
    echo "run_sim.sh: rendering plots..."
    export MPLBACKEND=Agg
    ROOT_FILE="$RUN_DIR/phonon_steps.root"
    (
      cd "$RUN_DIR/plots"
      # ORDER MATTERS. The animation is by far the most expensive step, and it
      # used to run BEFORE the efficiency summary — so a slow or hung GIF also
      # withheld efficiency.txt, the number most runs are actually for. Cheap
      # and informative first; the GIF last and opt-in.
      # Density plots bin every step position, so they are only meaningful on a
      # full ntuple. In reduced mode the file holds birth and death rows only,
      # which would render as a plausible-looking but wrong "density".
      if [[ "$RISQ_NTUPLE_MODE" == "full" ]]; then
        ana_py "$REPO_DIR/AnalysisTools/phonon_radial_density_root.py" \
            --input "$ROOT_FILE" --output phonon_density
      else
        echo "run_sim.sh: skipping phonon_density_* (needs RISQ_NTUPLE_MODE=full)"
      fi
      # ana_py "$REPO_DIR/AnalysisTools/plot_geometry.py" \
      #     --run "$RUN_DIR" --out geometry.png
      # Arrival-time / collection-efficiency summary. Only meaningful when the
      # run actually collected phonons; it says so and exits otherwise.
      ana_py "$REPO_DIR/AnalysisTools/phonon_arrival_time.py" \
          --run "$RUN_DIR" --output phonon \
          | tee "$RUN_DIR/config/efficiency.txt" || true
      # Unbinned phonon injection list for the kinetic (Vodolazov) model.
      if [[ -f "$RUN_DIR/RISQTutorial_hits.txt" && \
            $(wc -l < "$RUN_DIR/RISQTutorial_hits.txt") -gt 1 ]]; then
        ana_py "$REPO_DIR/AnalysisTools/wire_field.py" \
            --write-injections "$RUN_DIR" || true
      fi
      # triple view: the plain XZ panel draws the 280 nm oxide 35x too thick,
      # so oxide phonons vanish into a sub-pixel line without the zoom panel.
      if [[ "$DO_GIF" == "1" && "$RISQ_NTUPLE_MODE" != "full" ]]; then
        echo "run_sim.sh: skipping phonons.gif — needs RISQ_NTUPLE_MODE=full" >&2
      elif [[ "$DO_GIF" == "1" ]]; then
        echo "run_sim.sh: rendering animation (slow — loads the whole ntuple)..."
        ana_py "$REPO_DIR/AnalysisTools/make_animation.py" "$ROOT_FILE" \
            --event "$EVENT" --view triple --out phonons.gif --no-desktop
      else
        echo "run_sim.sh: skipping phonons.gif (pass --gif to render it)"
      fi
    ) >> "$RUN_DIR/config/run.log" 2>&1 \
      || echo "run_sim.sh: WARNING — plotting failed, see config/run.log" >&2
    echo "run_sim.sh: plots in $DISPLAY_DIR/plots/"
  fi
fi

# RISQ_KEEP_ONLY_INJECTIONS=1 (campaign jobs): write injections.parquet if it is not there yet, then delete the
# big intermediate files (phonon_steps.root, RISQTutorial_hits.txt). Only deletes when the parquet exists.
if [[ "${RISQ_KEEP_ONLY_INJECTIONS:-0}" == "1" ]]; then
  if [[ ! -f "$RUN_DIR/injections.parquet" && -f "$RUN_DIR/RISQTutorial_hits.txt" && \
        $(wc -l < "$RUN_DIR/RISQTutorial_hits.txt") -gt 1 ]]; then
    ana_py "$REPO_DIR/AnalysisTools/wire_field.py" --write-injections "$RUN_DIR" \
        >> "$RUN_DIR/config/run.log" 2>&1 || true
  fi
  if [[ -f "$RUN_DIR/injections.parquet" ]]; then
    rm -f "$RUN_DIR/phonon_steps.root" "$RUN_DIR/RISQTutorial_hits.txt"
    echo "run_sim.sh: RISQ_KEEP_ONLY_INJECTIONS=1 -> kept injections.parquet, deleted phonon_steps.root and the hits file" \
      | tee -a "$RUN_DIR/config/run.log"
  else
    echo "run_sim.sh: WARNING — RISQ_KEEP_ONLY_INJECTIONS=1 but no injections.parquet; keeping all files" >&2
  fi
fi

echo "run_sim.sh: done -> $DISPLAY_DIR"
