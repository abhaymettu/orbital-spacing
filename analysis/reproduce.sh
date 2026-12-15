#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P=${ANALYSIS_PYTHON:-${P:-python3}}
Q=${PDF_PYTHON:-${PDFP:-$P}}
export IMAGE_PYTHON=${IMAGE_PYTHON:-$P}
if [ -n "${PYTHONOPTIMIZE:-}" ]; then echo "Enable Python assertions for verification." >&2; exit 1; fi
"$P" -B -c 'import sys, numpy, scipy; print(sys.version,"numpy",numpy.__version__,"scipy",scipy.__version__)'
"$Q" -B -c 'import pypdf;print("pypdf",pypdf.__version__)'
"$IMAGE_PYTHON" -B -c 'import PIL;print("Pillow",PIL.__version__)'
Rscript --vanilla -e 'cat(R.version.string,"\n")'
"$Q" -B inputs.py "$@"
py(){ local f; for f in "$@"; do echo "== $f"; "$P" -B "$f"; done; }
extract(){ local f; for f in "$@"; do echo "== $f"; "$Q" -B "$f"; done; }
check(){ echo "== $1"; Rscript --vanilla "$1"; }
(
 cd kepler
 mkdir -p results work
 extract inspect_figure.py
 py cks.py point_check.py
)
(
 cd chains
 mkdir -p results work
 extract extract.py
 py nesting.py
 check readback.R
)
(
 cd panels
 mkdir -p results work
 extract inspect_source.py inspect_extra.py journal_extra.py wsize_pdf.py
 py graph.py reconstruct.py sourcepoints.py
 check independent.R
 py past.py candidates.py identify.py catalogue.py check_left.py inference.py
 check audit.R
 py audit_check.py union.py overlap.py displaced.py parent.py
 check parent_check.R
 py rangecheck.py radius.py arrange.py
 check ordercheck.R
 py ordercheck.py detect.py span.py compare_catalogues.py pairing.py
 check pairing_check.R
 py downstream.py
 check size_check.R
 py residual.py wsize.py
 check components.R
 py cutoff.py ranks.py tail.py
 check cutoff_check.R
 py selection.py figdata.py context_check.py
 check select_check.R
)
Rscript --vanilla verify_core.R panels/results
"$P" -B compare_public.py
Rscript --vanilla plot.R panels/results regenerated
echo 'EXTENDED REPLAY PASS'
