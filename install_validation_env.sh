#!/usr/bin/env bash
# Create the validation environment (Route A: no pysam, no local SeqRepo).
# Usage: ./install_validation_env.sh [venv_dir]
set -euo pipefail

VENV="${1:-.venv-validation}"
PY="${PYTHON:-python3}"

echo "== creating $VENV with $($PY -V) =="
"$PY" -m venv "$VENV"

if [ -x "$VENV/bin/python" ]; then PYV="$VENV/bin/python"; else PYV="$VENV/Scripts/python.exe"; fi

"$PYV" -m pip install --upgrade pip -q
"$PYV" -m pip install -r requirements-validation.txt
# hgvs last and without dependency resolution: see the note in the
# requirements file for why biocommons.seqrepo and pysam are left out
"$PYV" -m pip install --no-deps "hgvs>=1.5.4"

echo
echo "== verifying =="
"$PYV" - <<'PYCHECK'
import importlib.util as u, os
for k in ("HGVS_SEQREPO_DIR", "HGVS_SEQREPO_URL"):
    if os.environ.get(k):
        print(f"[warn] {k} is set; on this route it will pull in "
              f"biocommons.seqrepo/pysam. unset it, or use Route B.")
import hgvs, hgvs.parser, hgvs.normalizer, hgvs.validator
import hgvs.assemblymapper, hgvs.dataproviders.uta
from hgvs.dataproviders.seqfetcher import SeqFetcher
print("hgvs", hgvs.__version__)
print("pysam installed:", u.find_spec("pysam") is not None, "(False is expected here)")
print("sequence source:", SeqFetcher().source)
v = hgvs.parser.Parser().parse_hgvs_variant("NM_000169.3:c.1244T>C")
print("parser OK:", v)
PYCHECK

cat <<'NOTE'

Next:
  1. export UTA_DB_URL=postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20210129
  2. check the UTA port is open (institutional networks often block 5432):
       python -c "import socket; socket.create_connection(('uta.biocommons.org',5432),10); print('UTA reachable')"
     if blocked:
       docker run -d --name uta -p 5432:5432 biocommons/uta:uta_20210129
       export UTA_DB_URL=postgresql://anonymous:anonymous@localhost/uta/uta_20210129
  3. python validate_hgvs.py --table <harmonised.csv> --out-dir results/validation
NOTE
