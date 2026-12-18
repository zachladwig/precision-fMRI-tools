#!/usr/bin/env bash
set -euo pipefail

dlabel=$1
output=$2
# Optional arguments: MNI fsLR 32k surface prefix and resources directory, then color file.
resources=${4:-$(cd "$(dirname "$0")/../../resources" && pwd)}
prefix=${3-"$resources/32k_ConteAtlas_v2_distribute/Conte69"}
wb=/projects/illinois/las/psych/cgratton/Scripts/workbench2/bin_linux64/wb_command
ref="$resources/MNI152_T1_2mm.nii.gz"
colors=${5:-"$resources/lynch17_colorfile.txt"}

for hemi in L R; do
    for kind in midthickness white pial; do
        surface="$prefix.$hemi.$kind.32k_fs_LR.surf.gii"
        [[ -s "$surface" ]] || { echo "Missing surface: $surface" >&2; exit 1; }
    done
done

tmp=$(mktemp -d /tmp/dlabel_mni.XXXXXX)

"$wb" -cifti-separate "$dlabel" COLUMN \
    -label CORTEX_LEFT "$tmp/L.label.gii" \
    -label CORTEX_RIGHT "$tmp/R.label.gii"

for hemi in L R; do
    "$wb" -label-to-volume-mapping "$tmp/$hemi.label.gii" \
        "$prefix.$hemi.midthickness.32k_fs_LR.surf.gii" \
        "$ref" "$tmp/$hemi.nii.gz" \
        -ribbon-constrained \
        "$prefix.$hemi.white.32k_fs_LR.surf.gii" \
        "$prefix.$hemi.pial.32k_fs_LR.surf.gii"
done

mkdir -p "$(dirname "$output")"
"$wb" -volume-math 'max(L,R)' "$tmp/combined.nii.gz" \
    -var L "$tmp/L.nii.gz" -var R "$tmp/R.nii.gz"
"$wb" -volume-label-import "$tmp/combined.nii.gz" "$colors" "$output" -discard-others
rm -r "$tmp"
