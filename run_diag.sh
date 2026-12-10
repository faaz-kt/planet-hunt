#!/bin/sh
# Colab: download the sector-40 light curves (compare_versions' downloader), then run diag_long.py.
cd "$(dirname "$0")"
python -c "import compare_versions as c; c.fetch_all()"
HOME="$PWD/data_home" MPLCONFIGDIR="$PWD/data_home/.matplotlib" python -u diag_long.py
echo DIAG-DONE
