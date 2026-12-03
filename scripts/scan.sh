#!/usr/bin/env bash
#
# scan.sh — sweep run_sim.sh over one or more parameter axes.
#
# It ONLY launches runs. No analysis, no plots, no new output format: every
# point is an ordinary run_sim.sh directory, so everything that already reads a
# run keeps working. Tabulate a finished scan with
# AnalysisTools.phonon_arrival_time.summarize() (see AnalysisTools/README.md).
#
# Usage:
#   scripts/scan.sh <macro> <tag> [extra run_sim.sh args...]
#
# Axes are space-separated env vars. An axis you don't set collapses to one
# value, so it is not swept. All active axes are swept as a full product.
#
#   TIME_CUTS   phonon time cut, ns    $RISQ_MAX_TRACK_TIME_NS
#   BOUNCES     max phonon bounces     $G4CMP_PHON_BOUNCES
#   FILM_ABS    sensor absorption      $RISQ_FILM_ABSORPTION
#   PAI         off|pai|pai_photon     $RISQ_PAI
#   PAI_PARTS   all|proton|...         $RISQ_PAI_PARTICLES
#   LATTICE     0|1, oxide lattice     $RISQ_SIO2_LATTICE
#   LATTICEDATA CrystalMaps tree       $G4LATTICEDATA
#   SEEDS       --seed values          (see NOTE below)
#
# A value of `none`, `def` or `_` means "leave that knob at its in-code
# default", so a scan can include the default point:  BOUNCES="100 400 none"
#
#   DRYRUN=1    print the plan and launch nothing
#
# Examples:
#   TIME_CUTS="500 1000 2000 4000" LATTICE=1 FILM_ABS=0.9 \
#     scripts/scan.sh throwProton_collect_120gev.mac timecut
#
#   PAI="off pai" LATTICE=1 FILM_ABS=0.9 \
#     scripts/scan.sh throwProton_collect_120gev.mac paiab --seed 12345
#
# NOTE ON STATISTICS. Prefer several protons in ONE run (edit /run/beamOn in the
# macro) over several seeded runs: the ntuple's `event` column separates them,
# so per-event spread gives the error bar at one process startup instead of N.
# Sweep SEEDS only when you want independent repeats of a whole point.
#
# NOTE ON DISK. A 120 GeV proton writes ~400 MB without the oxide lattice and
# ~1.2 GB with it. Multiply before launching a wide scan.
#
# Runs land in the normal place, tagged  <tag>__<point>:
#   outputs/<stamp>_<macro>_<tag>__<point>/
# so a whole scan is  outputs/*_<tag>__*
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

MACRO="${1:?usage: scripts/scan.sh <macro> <tag> [run_sim.sh args...]}"
TAG="${2:?usage: scripts/scan.sh <macro> <tag> [run_sim.sh args...]}"
shift 2

read -r -a A_TIME  <<< "${TIME_CUTS:-_}"
read -r -a A_BOUNCE <<< "${BOUNCES:-_}"
read -r -a A_FILM  <<< "${FILM_ABS:-_}"
read -r -a A_PAI   <<< "${PAI:-_}"
read -r -a A_PART  <<< "${PAI_PARTS:-_}"
read -r -a A_LAT   <<< "${LATTICE:-_}"
read -r -a A_LDATA <<< "${LATTICEDATA:-_}"
read -r -a A_SEED  <<< "${SEEDS:-_}"

# An axis with more than one value is "swept" and goes into the point name;
# a collapsed axis is constant across the scan and would only add noise.
swept() { [ "$1" -gt 1 ] && echo 1 || echo 0; }
S_TIME=$(swept ${#A_TIME[@]});   S_BOUNCE=$(swept ${#A_BOUNCE[@]})
S_FILM=$(swept ${#A_FILM[@]});   S_PAI=$(swept ${#A_PAI[@]})
S_PART=$(swept ${#A_PART[@]});   S_LAT=$(swept ${#A_LAT[@]})
S_LDATA=$(swept ${#A_LDATA[@]}); S_SEED=$(swept ${#A_SEED[@]})

# _/none/def/default -> empty env var, i.e. the in-code default.
defenv() { case "${1,,}" in _|none|def|default) echo "" ;; *) echo "$1" ;; esac; }
# Make a value safe for a directory name (0.9 -> 0p9, a path -> its basename).
tok() { basename "$1" | tr '.' 'p' | tr -cd '[:alnum:]p_-'; }

total=$(( ${#A_TIME[@]} * ${#A_BOUNCE[@]} * ${#A_FILM[@]} * ${#A_PAI[@]} \
        * ${#A_PART[@]} * ${#A_LAT[@]} * ${#A_LDATA[@]} * ${#A_SEED[@]} ))
echo "### scan '$TAG': $total run(s) of $MACRO"
echo "### axes: TIME_CUTS=(${A_TIME[*]}) BOUNCES=(${A_BOUNCE[*]}) FILM_ABS=(${A_FILM[*]})"
echo "###       PAI=(${A_PAI[*]}) PAI_PARTS=(${A_PART[*]}) LATTICE=(${A_LAT[*]})"
echo "###       LATTICEDATA=(${A_LDATA[*]}) SEEDS=(${A_SEED[*]})"
[ -n "${DRYRUN:-}" ] && echo "### DRYRUN: printing the plan only."

i=0
for time in "${A_TIME[@]}"; do
 for bounce in "${A_BOUNCE[@]}"; do
  for film in "${A_FILM[@]}"; do
   for pai in "${A_PAI[@]}"; do
    for part in "${A_PART[@]}"; do
     for lat in "${A_LAT[@]}"; do
      for ldata in "${A_LDATA[@]}"; do
       for seed in "${A_SEED[@]}"; do
        i=$((i + 1))

        name=""
        [ "$S_TIME"   = 1 ] && name="${name}${name:+_}t$(tok "$time")"
        [ "$S_BOUNCE" = 1 ] && name="${name}${name:+_}b$(tok "$bounce")"
        [ "$S_FILM"   = 1 ] && name="${name}${name:+_}a$(tok "$film")"
        [ "$S_PAI"    = 1 ] && name="${name}${name:+_}$(tok "$pai")"
        [ "$S_PART"   = 1 ] && name="${name}${name:+_}$(tok "$part")"
        [ "$S_LAT"    = 1 ] && name="${name}${name:+_}lat$(tok "$lat")"
        [ "$S_LDATA"  = 1 ] && name="${name}${name:+_}$(tok "$ldata")"
        [ "$S_SEED"   = 1 ] && name="${name}${name:+_}s$(tok "$seed")"
        [ -z "$name" ] && name="single"

        e_time="$(defenv "$time")";   e_bounce="$(defenv "$bounce")"
        e_film="$(defenv "$film")";   e_pai="$(defenv "$pai")"
        e_part="$(defenv "$part")";   e_lat="$(defenv "$lat")"
        e_ldata="$(defenv "$ldata")"; e_seed="$(defenv "$seed")"

        echo "### [$i/$total] ${TAG}__${name}  (time=${e_time:-def} bounce=${e_bounce:-def}" \
             "film=${e_film:-def} pai=${e_pai:-off} lat=${e_lat:-def} seed=${e_seed:-def})"
        [ -n "${DRYRUN:-}" ] && continue

        # Every knob here is an ENV VAR on purpose: scan.sh must never edit a
        # macro. NB /g4cmp/paiMode cannot work from a macro at all — the physics
        # list is built in RISQTutorial.cc:36, before the macro is read.
        env \
          ${e_time:+RISQ_MAX_TRACK_TIME_NS="$e_time"} \
          ${e_bounce:+G4CMP_PHON_BOUNCES="$e_bounce"} \
          ${e_film:+RISQ_FILM_ABSORPTION="$e_film"} \
          ${e_pai:+RISQ_PAI="$e_pai"} \
          ${e_part:+RISQ_PAI_PARTICLES="$e_part"} \
          ${e_lat:+RISQ_SIO2_LATTICE="$e_lat"} \
          ${e_ldata:+G4LATTICEDATA="$e_ldata"} \
          "$DIR/run_sim.sh" "$MACRO" --tag "${TAG}__${name}" --plots \
            ${e_seed:+--seed "$e_seed"} "$@"
       done
      done
     done
    done
   done
  done
 done
done

echo "### scan '$TAG' done. Points:"
ls -d "$DIR/../outputs"/*_"${TAG}"__* 2>/dev/null | sed 's|.*/|  |' || echo "  (none)"
