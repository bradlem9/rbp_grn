#!/usr/bin/env bash
# SUPPA2 from GitHub. The PyPI wheel (SUPPA 2.3) ships without suppa.py, and
# current statsmodels removed the import SUPPA uses, so patch that one line.
set -euo pipefail
DEST=${1:-tools/SUPPA}
[ -d "$DEST" ] || git clone --depth 1 https://github.com/comprna/SUPPA "$DEST"
sed -i 's/from statsmodels.sandbox.stats.multicomp import multipletests/from statsmodels.stats.multitest import multipletests/' \
  "$DEST/lib/diff_tools.py"
python "$DEST/suppa.py" diffSplice -h > /dev/null && echo "SUPPA ready: python $DEST/suppa.py"
