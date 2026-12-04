#!/usr/bin/env bash
# make-campaign.sh <tag> [env.sif] [out.sif]
#
# Build the thin campaign image from smspd-campaign.def: export RISQTutorial and Tmod_pyTDGL at <tag>
# with `git archive` into build-ctx/, and pass the commit hashes and the env image's sha256 as build
# args. The tag must exist in BOTH repos. Nothing is committed or pushed.
#
#   cd ~/g4cmp-project/RISQTutorial/containers
#   APPTAINER_TMPDIR=/tmp/$USER-apptainer ./make-campaign.sh campaign-v1
set -euo pipefail
TAG=${1:?usage: make-campaign.sh <tag> [env.sif] [out.sif]}
ENV_SIF=$(realpath "${2:-smspd-env.sif}")
OUT=${3:-smspd-campaign-$TAG.sif}
HERE=$(cd "$(dirname "$0")" && pwd)
RISQ=$(cd "$HERE/.." && pwd)
TDGL=$(cd "$HERE/../../Tmod_pyTDGL" && pwd)

cd "$HERE"
[[ -f "$ENV_SIF" ]] || { echo "env image not found: $ENV_SIF" >&2; exit 1; }
RISQ_COMMIT=$(git -C "$RISQ" rev-parse --verify "$TAG^{commit}")
TDGL_COMMIT=$(git -C "$TDGL" rev-parse --verify "$TAG^{commit}")
ENV_SHA256=$(sha256sum "$ENV_SIF" | cut -d' ' -f1)

mkdir -p build-ctx
git -C "$RISQ" archive --format=tar --prefix=RISQTutorial/ "$TAG" > build-ctx/RISQTutorial.tar
git -C "$TDGL" archive --format=tar --prefix=Tmod_pyTDGL/  "$TAG" > build-ctx/Tmod_pyTDGL.tar

echo "tag $TAG: RISQTutorial $RISQ_COMMIT, Tmod_pyTDGL $TDGL_COMMIT, env sha256 $ENV_SHA256"
apptainer build --fakeroot \
  --build-arg ENV_SIF="$ENV_SIF" --build-arg ENV_SHA256="$ENV_SHA256" \
  --build-arg TAG="$TAG" --build-arg RISQ_COMMIT="$RISQ_COMMIT" --build-arg TDGL_COMMIT="$TDGL_COMMIT" \
  "$OUT" smspd-campaign.def
rm -rf build-ctx
sha256sum "$OUT" | tee "$OUT.sha256"
