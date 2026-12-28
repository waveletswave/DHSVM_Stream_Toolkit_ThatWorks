#!/usr/bin/env bash
# =====================================================================
# setup.sh  -  everything the Chiwawa and EF5 scripts need
#
# Puts in $CHI_WORK (default ~/chiwawa_ef5):
#   venv/        Python 3.12 environment that can use the system's osgeo
#   wader/       github.com/waveletswave/wader, pinned: builds DHSVM,
#                fetches PNNL's Chiwawa case, runs it
#   cache/       DHSVM e6f333d and the Chiwawa case (68 MB)
#   ef5_fork/    github.com/chrimerss/EF5, pinned and built
#   results/     ef5_mass_balance.txt
#
# With --official it also builds HyDROSLab/EF5 d71621b, whose -Werror GCC
# 13 does not get through: the flag is taken out of configure.ac and
# Makefile.am of the build copy. The mass balance test of the fork is then
# run on both programs.
#
# System packages (Ubuntu 24.04):
#   apt-get install -y grass-core python3-gdal gdal-bin python3.12-venv \
#       cmake gcc g++ make git autoconf automake libgeotiff-dev \
#       libtiff-dev zlib1g-dev
#
# Usage:  bash setup.sh [--official]
# =====================================================================
set -euo pipefail

WORK="${CHI_WORK:-$HOME/chiwawa_ef5}"
export WADER_CACHE="${WADER_CACHE:-$WORK/cache}"
WADER_DIR="${WADER_DIR:-$WORK/wader}"
PYTHON="${PYTHON:-/usr/bin/python3.12}"        # the Python that apt's osgeo is built for
WADER_COMMIT=38c2e600b418688adb6412fc72eb8a4d2e29250a
FORK_COMMIT=ac5b5132d1997829ff1f097731219da8991e83af
OFFICIAL_COMMIT=d71621b
mkdir -p "$WORK/results"

for tool in grass gdalinfo cmake gcc g++ make git autoreconf "$PYTHON"; do
  command -v "$tool" >/dev/null || { echo "missing: $tool (see the package list in setup.sh)" >&2; exit 1; }
done
"$PYTHON" -c 'from osgeo import gdal' 2>/dev/null ||
  "$PYTHON" -c 'import osgeo' || { echo "missing: python3-gdal for $PYTHON" >&2; exit 1; }

checkout() {  # checkout <url> <commit> <folder>
  if [ ! -d "$3/.git" ]; then git clone -q "$1" "$3"; fi
  git -C "$3" checkout -q "$2"
}

echo ">>> Python environment"
if [ ! -x "$WORK/venv/bin/python" ]; then
  "$PYTHON" -m venv --system-site-packages "$WORK/venv"
  # apt's osgeo is compiled against NumPy 1, which caps the rest
  "$WORK/venv/bin/pip" install -q "numpy<2" "pandas<3" "scipy<1.15" "matplotlib<3.10" \
      "shapely<2.1" "rasterio<1.5" "geopandas<1.2" "pyflwdir<0.6" "pyproj<3.8"
fi

echo ">>> DHSVM and the Chiwawa case"
if [ -d "$WADER_DIR" ]; then
  # A folder that is there is used as it is, so that a working copy of wader
  # can be tried. Say so when it is not the pinned version.
  found="$(git -C "$WADER_DIR" rev-parse HEAD 2>/dev/null || echo "no git commit")"
  if [ "$found" != "$WADER_COMMIT" ]; then
    echo "warning: $WADER_DIR is at $found, not at the pinned $WADER_COMMIT." >&2
    echo "         The records were made with the pinned version, which is fetched when this folder is not there." >&2
  fi
else
  checkout https://github.com/waveletswave/wader.git "$WADER_COMMIT" "$WADER_DIR"
fi
"$WORK/venv/bin/pip" install -q -e "$WADER_DIR"
bash "$WADER_DIR/scripts/build_dhsvm.sh"
[ -f "$WADER_CACHE/cases/chiwawa-e6f333d/MANIFEST.json" ] ||
  "$WORK/venv/bin/python" "$WADER_DIR/cases/chiwawa/fetch.py"

echo ">>> EF5"
build_ef5() {  # build_ef5 <folder>
  [ -x "$1/bin/ef5" ] && return
  (cd "$1" && autoreconf --force --install && ./configure && make -j"$(nproc)") > "$1/build.log" 2>&1 ||
    { tail -n 20 "$1/build.log" >&2; return 1; }
}
checkout https://github.com/chrimerss/EF5.git "$FORK_COMMIT" "$WORK/ef5_fork"
build_ef5 "$WORK/ef5_fork"
programs=(ef5_fork)
if [ "${1:-}" = "--official" ]; then
  checkout https://github.com/HyDROSLab/EF5.git "$OFFICIAL_COMMIT" "$WORK/ef5_official"
  sed -i 's/ -Werror//' "$WORK/ef5_official/configure.ac" "$WORK/ef5_official/Makefile.am"
  build_ef5 "$WORK/ef5_official"
  programs+=(ef5_official)
fi
: > "$WORK/results/ef5_mass_balance.txt"
for program in "${programs[@]}"; do
  {
    echo "== $program $(git -C "$WORK/$program" log -1 --format='%h %cs')"
    python3 "$WORK/ef5_fork/tests/mass_balance/basin_test.py" "$WORK/$program/bin/ef5" \
        "$WORK/mass_balance_$program" || true       # the test exits 1 when a case fails
  } | tee -a "$WORK/results/ef5_mass_balance.txt"
done
echo ">>> ready: $WORK"
