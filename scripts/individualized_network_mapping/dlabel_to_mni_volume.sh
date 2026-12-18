#!/usr/bin/env bash
set -euo pipefail

dlabel=$1
output=$2
folder=$(cd "$(dirname "$0")/.." && pwd)
wb=/projects/illinois/las/psych/cgratton/Scripts/workbench2/bin_linux64/wb_command
surfaces="$folder/resources/32k_ConteAtlas_v2_distribute"
ref="$folder/resources/MNI152_T1_2mm.nii.gz"
colors="$folder/resources/lynch17_colorfile.txt"

tmp=$(mktemp -d /tmp/dlabel_mni.XXXXXX)

"$wb" -cifti-separate "$dlabel" COLUMN \
    -label CORTEX_LEFT "$tmp/L.label.gii" \
    -label CORTEX_RIGHT "$tmp/R.label.gii"

for hemi in L R; do
    "$wb" -label-to-volume-mapping "$tmp/$hemi.label.gii" \
        "$surfaces/Conte69.$hemi.midthickness.32k_fs_LR.surf.gii" \
        "$ref" "$tmp/$hemi.nii.gz" \
        -ribbon-constrained \
        "$surfaces/Conte69.$hemi.white.32k_fs_LR.surf.gii" \
        "$surfaces/Conte69.$hemi.pial.32k_fs_LR.surf.gii"
done

mkdir -p "$(dirname "$output")"
"$wb" -volume-math 'max(L,R)' "$tmp/combined.nii.gz" \
    -var L "$tmp/L.nii.gz" -var R "$tmp/R.nii.gz"
"$wb" -volume-label-import "$tmp/combined.nii.gz" "$colors" "$output" -discard-others
rm -r "$tmp"
