#!/bin/bash
# Sizes and SHA-256 of the inputs, in the format of MANIFEST.csv, to check a download against it:
#   inputs/make_manifest.sh <data>/inputs > my_manifest.csv && diff my_manifest.csv inputs/MANIFEST.csv
# A folder (file geodatabase, HRL tiles) is hashed as the SHA-256 of the "sha256  relative-path" list of its
# files, sorted by path; GDAL *.lock files are left out.
set -euo pipefail
I="${1:?give the inputs folder}"
echo "path,kind,files,bytes,sha256"
for name in GeoDanmark.gdb Marker_2024.gpkg Oekologiske_arealer_2024.gpkg CHR24.gpkg Markkrat_2024.gpkg \
            GLM_Fortidsminder_2024.gpkg BES_NATURTYPER_GDB.gdb DHM_2015.gdb USDAsoiltype.gdb DK_10km_grid.gdb \
            HRL2018/DLT HRL2018/IMD; do
  src="$I/$name"
  if [ -d "$src" ]; then
    n=$(find -L "$src" -type f ! -name "*.lock" | wc -l)
    b=$(find -L "$src" -type f ! -name "*.lock" -printf '%s\n' | awk '{s+=$1} END {print s}')
    h=$(cd "$src" && find -L . -type f ! -name "*.lock" -print0 | LC_ALL=C sort -z | xargs -0 sha256sum | sha256sum | cut -d' ' -f1)
    echo "$name,folder,$n,$b,$h"
  elif [ -f "$src" ]; then
    echo "$name,file,1,$(stat -L -c %s "$src"),$(sha256sum "$src" | cut -d' ' -f1)"
  else
    echo "$name,missing,0,0,"
  fi
done
