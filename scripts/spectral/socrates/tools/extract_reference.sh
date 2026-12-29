#!/bin/bash
# Extract Giri's/THAI reference spectral files (incl. hitran_files/N2-N2_2021.cia)
# from local branch pr211 into debug_data/socrates_spectral/reference/.
set -euo pipefail
ROOT="$(git rev-parse --show-toplevel)"
DEST="$ROOT/debug_data/socrates_spectral/reference"
mkdir -p "$DEST"
git -C "$ROOT" archive pr211 climt/_lib/socrates/spectral_files_THAI \
  | tar -x -C "$DEST" --strip-components=3
echo "extracted to $DEST/spectral_files_THAI"
