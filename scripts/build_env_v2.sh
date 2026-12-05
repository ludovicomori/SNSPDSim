#!/usr/bin/env bash
#
# build_env_v2.sh — build RISQTutorial inside the smspd-env-v2 image
# (Geant4 11.4.3 + G4CMP g4cmp-V10-07-01), into its own build directory.
#
# Usage:
#   scripts/build_env_v2.sh [-j N] [--clean]
#
# Env:
#   CONTAINER        the env-v2 image (default /ceph/cms/store/user/lumori/containers/smspd-env-v2.sif)
#   RISQ_BUILD_DIR   build directory, relative to the repo (default build-env-v2)
#   APPTAINER        apptainer executable (default apptainer)
#   RISQ_APPTAINER_ARGS  extra words for `apptainer exec`, e.g. "--no-home"
#
# Flags from the image's %help (containers/smspd-env-v2.def). The repo is bound at /work,
# so the CMakeCache records /work paths: a build made here only runs through run_sim.sh
# with the same image (it binds the repo at /work too). Never mix with build-4p7 /
# build-merged, which are old-image (G4CMP V10-03-00) builds.
#
# Cost: a few minutes on 8 cores. Run it on a login node (or interactively); it does not
# need --fakeroot, only `apptainer exec`.
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONTAINER="${CONTAINER:-/ceph/cms/store/user/lumori/containers/smspd-env-v2.sif}"
BUILD_DIR="${RISQ_BUILD_DIR:-build-env-v2}"
APPTAINER="${APPTAINER:-apptainer}"
# shellcheck disable=SC2206
APPT_ARGS=(${RISQ_APPTAINER_ARGS:-})
JOBS=8; CLEAN=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    -j) JOBS="$2"; shift 2 ;;
    --clean) CLEAN=1; shift ;;
    -h|--help) awk 'NR > 1 && /^set -euo/ {exit} NR > 1' "$0"; exit 0 ;;
    *) echo "build_env_v2.sh: unknown argument '$1'" >&2; exit 2 ;;
  esac
done
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { echo "build_env_v2.sh: -j wants a positive integer" >&2; exit 2; }
[[ "$BUILD_DIR" != /* && "$BUILD_DIR" != *..* && -n "$BUILD_DIR" ]] || {
  echo "build_env_v2.sh: RISQ_BUILD_DIR must be a path inside the repo" >&2; exit 2; }
[[ -e "$CONTAINER" ]] || { echo "build_env_v2.sh: image not found: $CONTAINER" >&2; exit 1; }

# Refuse to configure on top of an old-image cache: cmake would keep the old G4CMP_DIR.
if [[ -f "$REPO_DIR/$BUILD_DIR/CMakeCache.txt" ]] && \
   ! grep -q '/opt/G4CMP-V10-07-01' "$REPO_DIR/$BUILD_DIR/CMakeCache.txt"; then
  if [[ $CLEAN -eq 1 ]]; then
    echo "build_env_v2.sh: --clean: removing $BUILD_DIR (configured against another G4CMP)"
  else
    echo "build_env_v2.sh: $BUILD_DIR holds a cache for another G4CMP; pass --clean to start over" >&2
    exit 1
  fi
fi
[[ $CLEAN -eq 1 ]] && rm -rf "${REPO_DIR:?}/$BUILD_DIR"

echo "build_env_v2.sh: building $REPO_DIR -> $BUILD_DIR in $CONTAINER (-j $JOBS)"
"$APPTAINER" exec ${APPT_ARGS[@]+"${APPT_ARGS[@]}"} -B "$REPO_DIR:/work" "$CONTAINER" bash -c "
  set -e
  source /etc/profile.d/geant4_g4cmp.sh
  cd /work
  mkdir -p '$BUILD_DIR'
  cmake -S . -B '$BUILD_DIR' -DCMAKE_BUILD_TYPE=Release \
        -DGeant4_DIR=/opt/geant4-11.4.3/lib/cmake/Geant4 \
        -DG4CMP_DIR=/opt/G4CMP-V10-07-01/cmake > '$BUILD_DIR/cmake.log' 2>&1 \
    || { tail -30 '$BUILD_DIR/cmake.log'; exit 1; }
  cmake --build '$BUILD_DIR' -j $JOBS 2>&1 | tee '$BUILD_DIR/make.log' | tail -5
  test \${PIPESTATUS[0]} -eq 0
  echo '--- checks ---'
  grep '^G4CMP_LIBRARY' '$BUILD_DIR/CMakeCache.txt' || true
  grep '^Geant4_DIR' '$BUILD_DIR/CMakeCache.txt'
  ldd '$BUILD_DIR/RISQTutorial' | grep -i -E 'g4cmp|libG4run'
  ! ldd '$BUILD_DIR/RISQTutorial' | grep -q 'not found'
"
echo "build_env_v2.sh: done. Expect libG4cmp.so from /opt/G4CMP-V10-07-01/lib and Geant4 from /opt/geant4-11.4.3/lib above."
