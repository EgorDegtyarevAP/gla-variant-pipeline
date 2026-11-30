#!/usr/bin/env python3
"""
validate_hgvs.py -- independent re-projection and validation of the harmonised
GLA variant table (Supplementary File S2; produces Supplementary Table S6).

Purpose
-------
The harmonisation pipeline of the manuscript maps every source record to
NM_000169.3 at the c. level and, for single-nucleotide variants, recomputes the
protein consequence from the reference CDS. Two steps in that chain are not
independent of the input databases:

  (1) records supplied only as genomic coordinates are placed on the transcript
      using the transcript-to-genome correspondence reported by the source
      itself, so there is no external check that the mapping is correct;
  (2) protein consequences of indels are carried over from the source and are
      never re-derived.

This script closes both gaps with a toolchain that shares no code and no
coordinate tables with the main pipeline:

  * HGVS parsing, validation and normalisation -- biocommons/hgvs
  * transcript/genome alignments              -- UTA (Universal Transcript Archive)
  * reference sequences                       -- SeqRepo
  * second opinion on every discordant record -- VariantValidator REST API

For each c. descriptor it reports: syntactic validity, reference-allele
agreement with the actual transcript sequence, the GRCh38 projection
(chrom/pos/ref/alt), the independently derived protein consequence (indels
included), and a verdict against the values carried in the input table and, if
supplied, against the source genomic coordinates.

Why the whole table and not a sample
------------------------------------
The rate-limited step is the VariantValidator web API, not the local
projection. biocommons/hgvs fetches the transcript alignment and the reference
sequences once and then works locally, so the full table costs minutes, not
quota. The web API is therefore used only as a second opinion on the records
that come out discordant -- normally a handful. Sampling would leave the
validation incomplete for no saving.

Installation
------------
Route A -- no pysam, works on any OS including Windows (recommended).

`hgvs` declares `biocommons.seqrepo` as a dependency, which in turn requires
`pysam`; `pysam` has no Windows wheels at all and no wheel for Python versions
newer than the ones its release supports, so pip falls back to building it from
source and fails while getting the build requirements. But `hgvs` imports
`biocommons.seqrepo` lazily, and only when HGVS_SEQREPO_DIR or
HGVS_SEQREPO_URL is set. With neither set, sequences are fetched from NCBI by
`bioutils` and neither package is ever touched, so both can be left out:

    python -m venv .venv && . .venv/bin/activate
    pip install psycopg2-binary attrs "bioutils<1.0,>=0.4.0" configparser \
                importlib_resources ipython parsley requests tqdm pandas
    pip install --no-deps "hgvs>=1.5.4"
    export UTA_DB_URL=postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20210129
    # do NOT set HGVS_SEQREPO_DIR or HGVS_SEQREPO_URL on this route

`psycopg2-binary` is listed explicitly because `hgvs` depends on `psycopg2`,
whose source build needs the PostgreSQL client headers; installing the binary
wheel first and then `hgvs` with `--no-deps` avoids that compile as well.

On this route every sequence would otherwise come over the network, so use
`--seq-cache`: the first request for an accession fetches one padded window,
writes it to disk, and serves every later slice locally. Re-runs are offline
for sequence data.

Route B -- local SeqRepo (faster, fully reproducible, ~15 GB; needs pysam, so
POSIX only: Linux, macOS, or WSL2 on Windows). Use a Python version for which
a pysam wheel exists; 3.12 is a safe choice.

    uv venv --python 3.12 .venv && . .venv/bin/activate   # or python3.12 -m venv
    pip install "hgvs>=1.5.4" biocommons.seqrepo seqrepo psycopg2-binary \
                bioutils requests pandas tqdm
    seqrepo -r /usr/local/share/seqrepo pull
    export HGVS_SEQREPO_DIR=/usr/local/share/seqrepo/2024-02-20
    export UTA_DB_URL=postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20210129

Either route needs outbound access to uta.biocommons.org on port 5432, which
institutional networks often block. Check before anything else:

    python -c "import socket; socket.create_connection(('uta.biocommons.org',5432),10); print('UTA reachable')"

If it is blocked, run UTA locally from the official image and point UTA_DB_URL
at it:

    docker run -d --name uta -p 5432:5432 biocommons/uta:uta_20210129
    export UTA_DB_URL=postgresql://anonymous:anonymous@localhost/uta/uta_20210129

Usage
-----
    # 1. local projection of the whole table
    python validate_hgvs.py \
        --table data/processed/GLA_harmonised.csv \
        --c-col "c.change" --p-col "p.change" \
        --out-dir results/validation

    # 2. same, plus comparison against the genomic coordinates as the source
    #    reported them (one row per c. descriptor)
    python validate_hgvs.py \
        --table data/processed/GLA_harmonised.csv \
        --source-coords data/raw/gnomad_v4.1.1_GLA_coords.csv \
        --out-dir results/validation

    # 3. second opinion from VariantValidator on the discordant records only
    python validate_hgvs.py \
        --table data/processed/GLA_harmonised.csv \
        --out-dir results/validation --vv-recheck

Outputs (in --out-dir)
----------------------
    table_S6_reprojection.tsv   one row per c. descriptor, all fields below
    validation_summary.md       counts and percentages for the Methods text
    validation_errors.tsv       records that could not be projected, with reason
    run_provenance.json         versions, data releases, parameters, timestamp

Exit status is non-zero if any record fails projection, so the script can be
wired into CI.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from dataclasses import dataclass, asdict, field
from datetime import datetime, timezone
from typing import Optional

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------

DEFAULT_TX = "NM_000169.3"
DEFAULT_ASSEMBLY = "GRCh38"
VV_ENDPOINT = (
    "https://rest.variantvalidator.org/VariantValidator/variantvalidator/"
    "{assembly}/{variant}/{tx}"
)
VV_MIN_INTERVAL_S = 1.0  # be a good citizen; the public API is shared

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*", "Sec": "U", "Xaa": "X",
}


# ---------------------------------------------------------------------------
# sequence cache (for the pysam-free route, where sequences come from NCBI)
# ---------------------------------------------------------------------------

class SequenceCache:
    """Disk cache in front of bioutils.seqfetcher.

    On the pysam-free route every reference base is fetched over the network,
    which for a few thousand variants is both slow and impolite. This cache
    stores, per accession, the intervals already retrieved; a request contained
    in a stored interval is served from disk, and a miss fetches one padded
    window rather than the few bases asked for. In practice the transcript is
    fetched once in full and the genome once per gene-sized window, after which
    the run touches the network only for UTA.

    The cache is keyed on accession and interval only, so it is safe to keep
    between runs and makes a re-run reproducible without network access to the
    sequence service.
    """

    def __init__(self, cache_dir: str, pad: int = 50_000, whole_below: int = 1_000_000):
        self.dir = cache_dir
        self.pad = pad
        self.whole_below = whole_below
        os.makedirs(cache_dir, exist_ok=True)
        self.index_path = os.path.join(cache_dir, "index.json")
        self.index = {}
        if os.path.exists(self.index_path):
            try:
                with open(self.index_path) as fh:
                    self.index = json.load(fh)
            except Exception:  # noqa: BLE001
                self.index = {}
        self.hits = 0
        self.misses = 0
        self._orig = None

    # -- storage -----------------------------------------------------------

    def _blob_path(self, ac: str, start: int, end: int) -> str:
        safe = re.sub(r"[^A-Za-z0-9._-]", "_", ac)
        return os.path.join(self.dir, f"{safe}_{start}_{end}.seq")

    def _save_index(self) -> None:
        tmp = self.index_path + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(self.index, fh)
        os.replace(tmp, self.index_path)

    def _lookup(self, ac: str, start: int, end: int) -> Optional[str]:
        for rec in self.index.get(ac, []):
            if rec["start"] <= start and end <= rec["end"]:
                path = self._blob_path(ac, rec["start"], rec["end"])
                if not os.path.exists(path):
                    continue
                with open(path) as fh:
                    blob = fh.read()
                return blob[start - rec["start"]: end - rec["start"]]
        return None

    def _store(self, ac: str, start: int, end: int, seq: str,
               whole: bool = False) -> None:
        with open(self._blob_path(ac, start, end), "w") as fh:
            fh.write(seq)
        self.index.setdefault(ac, []).append(
            {"start": start, "end": end, "whole": bool(whole)})
        self._save_index()

    # -- fetching ----------------------------------------------------------

    def fetch(self, ac: str, start_i=None, end_i=None) -> str:
        """Signature of bioutils.seqfetcher.fetch_seq (0-based, half-open)."""
        if start_i is None or end_i is None:
            # whole sequence: any stored interval that begins at 0 was itself
            # stored as a whole record, so it answers this request
            for rec in self.index.get(ac, []):
                if not rec.get("whole"):
                    continue
                path = self._blob_path(ac, rec["start"], rec["end"])
                if os.path.exists(path):
                    self.hits += 1
                    with open(path) as fh:
                        return fh.read()
            self.misses += 1
            seq = self._orig(ac)
            self._store(ac, 0, len(seq), seq, whole=True)
            return seq

        start_i, end_i = int(start_i), int(end_i)
        got = self._lookup(ac, start_i, end_i)
        if got is not None:
            self.hits += 1
            return got

        self.misses += 1
        # transcripts and other short records: take the whole thing once
        if ac.startswith(("NM_", "NR_", "NP_", "ENST", "ENSP", "XM_", "XR_")):
            seq = self._orig(ac)
            self._store(ac, 0, len(seq), seq, whole=True)
            return seq[start_i:end_i]

        # genomic: one padded window, which covers every variant in one gene
        w_start = max(0, start_i - self.pad)
        w_end = end_i + self.pad
        seq = self._orig(ac, w_start, w_end)
        self._store(ac, w_start, w_start + len(seq), seq)
        return seq[start_i - w_start: end_i - w_start]

    # -- installation ------------------------------------------------------

    def install(self) -> None:
        """Route every hgvs sequence request through this cache."""
        import bioutils.seqfetcher as bsf

        self._orig = bsf.fetch_seq
        bsf.fetch_seq = self.fetch
        # hgvs.dataproviders.seqfetcher binds the function at init time, so the
        # module attribute must be replaced before any SeqFetcher is built
        import hgvs.dataproviders.seqfetcher as hsf

        hsf.bioutils.seqfetcher.fetch_seq = self.fetch
        print(f"[info] sequence cache at {self.dir} "
              f"(pad {self.pad} bp); set --seq-cache '' to disable")

    def report(self) -> str:
        total = self.hits + self.misses
        pct = 100.0 * self.hits / total if total else 0.0
        return (f"sequence cache: {self.hits} hit(s), {self.misses} fetch(es) "
                f"({pct:.1f}% served locally)")


# ---------------------------------------------------------------------------
# protein-notation normalisation
# ---------------------------------------------------------------------------

def normalise_protein(p: Optional[str]) -> str:
    """Reduce a protein descriptor to a comparable canonical form.

    The input table mixes one- and three-letter codes, `*`/`Ter`, bare and
    parenthesised forms, and two frameshift conventions (`p.V339fs*5`,
    `p.Val339fs`). Comparing raw strings would manufacture discordance that is
    purely notational, so both sides are reduced to:

        <1-letter wt><position><1-letter alt>      e.g.  L415P
        <1-letter wt><position>fs                  frameshift, extension dropped
        <1-letter wt><position>=                   synonymous
        ""                                         not a protein-level change

    The frameshift extension length is deliberately discarded: it is a
    downstream prediction rather than part of the consequence, and the sources
    report it inconsistently.
    """
    if not p:
        return ""
    s = str(p).strip()
    if not s or s.startswith("c.") or s.startswith("n."):
        return ""
    s = re.sub(r"^[A-Za-z0-9_.]+:", "", s)       # drop NP_000160.1: prefix
    s = re.sub(r"^p\.", "", s)
    s = s.replace("(", "").replace(")", "")
    s = s.replace("%3D", "=")
    for three, one in AA3_TO_1.items():          # 3-letter -> 1-letter
        s = re.sub(three, one, s)
    s = s.replace("Ter", "*")
    s = re.sub(r"fs\*?\d*", "fs", s)             # fs*5 / fs12 -> fs
    s = re.sub(r"ext\*?\d*", "ext", s)
    s = s.replace(" ", "")
    if s.endswith("="):                          # L415= and L415L are the same
        s = s[:-1] + "="
    m = re.fullmatch(r"([A-Z*])(\d+)\1", s)
    if m:
        s = f"{m.group(1)}{m.group(2)}="
    return s


def normalise_allele(a: Optional[str]) -> str:
    return (a or "").strip().upper().replace("-", "")


# ---------------------------------------------------------------------------
# record
# ---------------------------------------------------------------------------

@dataclass
class Result:
    c_change: str
    hgvs_c_input: str = ""
    parsed: bool = False
    syntax_error: str = ""
    normalised_c: str = ""
    ref_check: str = ""          # ok | mismatch | not_applicable | error
    ref_check_detail: str = ""
    g_hgvs: str = ""
    chrom: str = ""
    pos: Optional[int] = None
    ref: str = ""
    alt: str = ""
    p_hgvs: str = ""
    p_derived_norm: str = ""
    p_table: str = ""
    p_table_norm: str = ""
    p_verdict: str = ""          # concordant | discordant | table_missing | not_derived
    src_chrom: str = ""
    src_pos: Optional[int] = None
    src_ref: str = ""
    src_alt: str = ""
    g_verdict: str = ""          # concordant | discordant | no_source | error
    is_indel: bool = False
    vv_status: str = ""
    vv_g_hgvs: str = ""
    vv_p_hgvs: str = ""
    vv_note: str = ""
    verdict: str = ""            # concordant | discordant | unresolved
    notes: list = field(default_factory=list)


# ---------------------------------------------------------------------------
# core
# ---------------------------------------------------------------------------

class Validator:
    def __init__(self, tx: str, assembly: str, strict_normalise: bool = False):
        import hgvs
        import hgvs.dataproviders.uta
        import hgvs.parser
        import hgvs.normalizer
        import hgvs.validator
        import hgvs.assemblymapper

        self.hgvs_version = hgvs.__version__
        self.tx = tx
        self.assembly = assembly

        try:
            self.hdp = hgvs.dataproviders.uta.connect()
        except Exception as e:  # noqa: BLE001
            url = os.environ.get("UTA_DB_URL", "(UTA_DB_URL not set; hgvs default)")
            raise SystemExit(
                f"[fatal] cannot connect to UTA: {e}\n"
                f"        UTA_DB_URL = {url}\n"
                f"        UTA is a PostgreSQL service on port 5432, which many\n"
                f"        institutional networks block. Check reachability:\n"
                f"          python -c \"import socket; "
                f"socket.create_connection(('uta.biocommons.org',5432),10); print('ok')\"\n"
                f"        If it is blocked, run it locally instead:\n"
                f"          docker run -d --name uta -p 5432:5432 biocommons/uta:uta_20210129\n"
                f"          export UTA_DB_URL=postgresql://anonymous:anonymous@localhost/uta/uta_20210129"
            ) from e
        self.uta_schema = getattr(self.hdp, "data_version", lambda: "unknown")()
        self.parser = hgvs.parser.Parser()
        # shuffle_direction=3 => 3'-shuffling, the HGVS convention
        self.norm = hgvs.normalizer.Normalizer(
            self.hdp, shuffle_direction=3, cross_boundaries=False
        )
        self.validator = hgvs.validator.Validator(self.hdp, strict=strict_normalise)
        self.am = hgvs.assemblymapper.AssemblyMapper(
            self.hdp,
            assembly_name=assembly,
            alt_aln_method="splign",
            replace_reference=True,
        )
        self.available_tx = self._transcript_check()

    def _transcript_check(self) -> list:
        """Confirm the requested transcript version is in UTA; list the rest."""
        try:
            rows = self.hdp.get_tx_for_gene("GLA") or []
        except Exception:
            return []
        acs = sorted({r[3] for r in rows if str(r[3]).startswith("NM_")})
        if self.tx not in acs:
            print(
                f"[warn] {self.tx} is not in this UTA release. GLA transcripts "
                f"available: {', '.join(acs) or 'none'}.\n"
                f"       Re-run with --tx <one of the above> and record the "
                f"version actually used in the Methods.",
                file=sys.stderr,
            )
        return acs

    # -- single record ------------------------------------------------------

    def run_one(self, c_change: str, p_table: str) -> Result:
        import hgvs.exceptions

        r = Result(c_change=c_change, p_table=p_table or "")
        r.p_table_norm = normalise_protein(p_table)
        r.is_indel = bool(re.search(r"del|dup|ins|inv", c_change or ""))

        raw = (c_change or "").strip()
        if not raw:
            r.syntax_error = "empty c. descriptor"
            r.verdict = "unresolved"
            return r
        r.hgvs_c_input = raw if ":" in raw else f"{self.tx}:{raw}"

        # 1. parse
        try:
            var_c = self.parser.parse_hgvs_variant(r.hgvs_c_input)
            r.parsed = True
        except hgvs.exceptions.HGVSParseError as e:
            r.syntax_error = str(e)
            r.verdict = "unresolved"
            return r

        # 2. reference-allele check against the actual transcript sequence.
        #    This is the step that makes the check independent: the base is read
        #    from SeqRepo, not from the source table.
        try:
            self.validator.validate(var_c)
            r.ref_check = "ok"
        except hgvs.exceptions.HGVSError as e:
            msg = str(e)
            if "does not agree with reference sequence" in msg:
                r.ref_check = "mismatch"
            else:
                r.ref_check = "error"
            r.ref_check_detail = msg

        # 3. normalise (3'-shuffled, reference filled in)
        try:
            var_c = self.norm.normalize(var_c)
            r.normalised_c = str(var_c)
        except hgvs.exceptions.HGVSError as e:
            r.normalised_c = str(var_c)
            r.notes.append(f"normalisation: {e}")

        # 4. project to the genome
        try:
            var_g = self.am.c_to_g(var_c)
            r.g_hgvs = str(var_g)
            r.chrom, r.pos, r.ref, r.alt = _split_g(var_g)
        except hgvs.exceptions.HGVSError as e:
            r.notes.append(f"c_to_g: {e}")

        # 5. derive the protein consequence -- for indels as well as SNVs
        try:
            var_p = self.am.c_to_p(var_c)
            r.p_hgvs = str(var_p)
            r.p_derived_norm = normalise_protein(var_p.posedit and str(var_p))
        except hgvs.exceptions.HGVSError as e:
            r.notes.append(f"c_to_p: {e}")

        # 6. verdicts
        if not r.p_derived_norm:
            r.p_verdict = "not_derived"
        elif not r.p_table_norm:
            r.p_verdict = "table_missing"
        elif r.p_derived_norm == r.p_table_norm:
            r.p_verdict = "concordant"
        else:
            r.p_verdict = "discordant"

        return r


def _split_g(var_g) -> tuple:
    """chrom/pos/ref/alt from an hgvs genomic SequenceVariant."""
    ac = var_g.ac
    chrom = ac
    m = re.match(r"NC_0000(\d\d)\.", ac)
    if m:
        n = int(m.group(1))
        chrom = {23: "X", 24: "Y"}.get(n, str(n))
    pe = var_g.posedit
    pos = pe.pos.start.base if pe and pe.pos else None
    ref = getattr(pe.edit, "ref", "") or ""
    alt = getattr(pe.edit, "alt", "") or ""
    return chrom, pos, normalise_allele(ref), normalise_allele(alt)


# ---------------------------------------------------------------------------
# VariantValidator second opinion
# ---------------------------------------------------------------------------

def vv_lookup(c_descriptor: str, tx: str, assembly: str, session) -> dict:
    url = VV_ENDPOINT.format(
        assembly=assembly,
        variant=c_descriptor.replace("/", "%2F"),
        tx=tx,
    )
    for attempt in range(4):
        try:
            resp = session.get(url, headers={"Content-Type": "application/json"}, timeout=60)
            if resp.status_code == 200:
                return resp.json()
            if resp.status_code in (429, 502, 503, 504):
                time.sleep(2 ** attempt * 2)
                continue
            return {"_error": f"HTTP {resp.status_code}"}
        except Exception as e:  # noqa: BLE001
            if attempt == 3:
                return {"_error": str(e)}
            time.sleep(2 ** attempt * 2)
    return {"_error": "exhausted retries"}


def apply_vv(r: Result, payload: dict, assembly: str) -> None:
    if "_error" in payload:
        r.vv_status = "error"
        r.vv_note = payload["_error"]
        return
    for key, body in payload.items():
        if key in ("flag", "metadata") or not isinstance(body, dict):
            continue
        r.vv_status = str(body.get("validation_warnings") or "ok")[:300] or "ok"
        r.vv_p_hgvs = body.get("hgvs_predicted_protein_consequence", {}).get("tlr", "") or ""
        loci = body.get("primary_assembly_loci", {}) or {}
        asm = loci.get(assembly.lower()) or loci.get(assembly) or {}
        r.vv_g_hgvs = asm.get("hgvs_genomic_description", "") or ""
        return
    r.vv_status = "no_record"


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", required=True, help="harmonised variant table (CSV/TSV)")
    ap.add_argument("--c-col", default="c.change")
    ap.add_argument("--p-col", default="p.change")
    ap.add_argument("--tx", default=DEFAULT_TX)
    ap.add_argument("--assembly", default=DEFAULT_ASSEMBLY)
    ap.add_argument("--source-coords", default=None,
                    help="CSV with the genomic coordinates as the source reported "
                         "them; needs columns c.change,chrom,pos,ref,alt")
    ap.add_argument("--out-dir", default="validation_out")
    ap.add_argument("--vv-recheck", action="store_true",
                    help="query VariantValidator for every non-concordant record")
    ap.add_argument("--vv-all", action="store_true",
                    help="query VariantValidator for every record (slow; only "
                         "needed if a reviewer asks for a fully independent "
                         "second projection of the whole table)")
    ap.add_argument("--seq-cache", default="seq_cache",
                    help="directory for the on-disk sequence cache used when "
                         "sequences come from NCBI (the pysam-free route). "
                         "Pass an empty string to disable. Ignored, harmlessly, "
                         "when HGVS_SEQREPO_DIR or HGVS_SEQREPO_URL is set.")
    ap.add_argument("--seq-cache-pad", type=int, default=50_000,
                    help="padding in bp around a genomic miss (default 50000)")
    ap.add_argument("--expect-descriptors", type=int, default=3505,
                    help="number of unique coding-level descriptors the input "
                         "should contain. Defaults to 3505, the size of the "
                         "harmonised table published as Table S1: a mismatch "
                         "means this is not the table the manuscript reports. "
                         "Pass 0 to disable the check.")
    ap.add_argument("--limit", type=int, default=0, help="debug: first N records only")
    args = ap.parse_args()

    import pandas as pd

    os.makedirs(args.out_dir, exist_ok=True)

    sep = "\t" if args.table.endswith((".tsv", ".tab")) else ","
    try:
        df = pd.read_csv(args.table, sep=sep, dtype=str).fillna("")
    except FileNotFoundError:
        print(f"[fatal] no such file: {args.table}", file=sys.stderr)
        return 2
    except Exception as e:  # noqa: BLE001
        print(f"[fatal] could not read {args.table} as {'TSV' if sep == chr(9) else 'CSV'}: {e}",
              file=sys.stderr)
        return 2
    if args.c_col not in df.columns:
        print(f"[fatal] column {args.c_col!r} not in {args.table}; columns are "
              f"{list(df.columns)}", file=sys.stderr)
        return 2

    # one row per unique coding-level descriptor: that is the key of the
    # harmonised table, so duplicates carry no extra information
    sub = df[[c for c in (args.c_col, args.p_col) if c in df.columns]].copy()
    sub = sub.drop_duplicates(subset=[args.c_col])
    n_unique = len(sub)
    n_snv_like = int(sub[args.c_col].astype(str).str.fullmatch(
        r"c\.[*\-+0-9_]+[ACGT]>[ACGT]").sum())
    print(f"[info] {n_unique} unique coding-level descriptors "
          f"({n_snv_like} match the SNV pattern)")

    # The input must be the harmonised table the manuscript reports, not an
    # earlier merge artefact: validating a different table would quote a
    # concordance denominator that does not match Table S1.
    if args.expect_descriptors and n_unique != args.expect_descriptors:
        print(
            f"\n[warn] this table has {n_unique} unique coding-level "
            f"descriptors, but {args.expect_descriptors} were expected.\n"
            f"       The published harmonised table (Table S1) is the one "
            f"produced at the END of the pipeline, after the multi-locus\n"
            f"       exclusion list has been applied -- normally "
            f"data/processed/variants_master.csv, not an intermediate merge\n"
            f"       under data/interim/. Check MANUSCRIPT.md for the file "
            f"behind Table S1, or pass --expect-descriptors 0 to proceed\n"
            f"       deliberately on a different table.\n",
            file=sys.stderr,
        )

    if args.limit:
        sub = sub.head(args.limit)
        print(f"[info] --limit {args.limit}: validating a subset, so the "
              f"concordance figures below are NOT publishable")

    src = {}
    if args.source_coords:
        sdf = pd.read_csv(args.source_coords, dtype=str).fillna("")
        need = {"c.change", "chrom", "pos", "ref", "alt"}
        missing = need - set(sdf.columns)
        if missing:
            print(f"[fatal] --source-coords lacks columns {sorted(missing)}", file=sys.stderr)
            return 2
        for _, row in sdf.iterrows():
            src[row["c.change"].strip()] = row
        print(f"[info] source coordinates supplied for {len(src)} descriptors")

    cache = None
    if args.seq_cache:
        if os.environ.get("HGVS_SEQREPO_DIR") or os.environ.get("HGVS_SEQREPO_URL"):
            print("[info] HGVS_SEQREPO_* is set, so sequences come from SeqRepo; "
                  "the on-disk sequence cache is not needed and stays off")
        else:
            cache = SequenceCache(args.seq_cache, pad=args.seq_cache_pad)
            cache.install()

    V = Validator(tx=args.tx, assembly=args.assembly)

    try:
        from tqdm import tqdm
    except ImportError:  # pragma: no cover
        def tqdm(x, **k):
            return x

    results: list[Result] = []
    for _, row in tqdm(list(sub.iterrows()), desc="projecting"):
        r = V.run_one(row[args.c_col], row.get(args.p_col, ""))

        s = src.get(str(row[args.c_col]).strip())
        if s is None:
            r.g_verdict = "no_source"
        else:
            r.src_chrom = str(s["chrom"]).replace("chr", "")
            r.src_pos = int(s["pos"]) if str(s["pos"]).strip().isdigit() else None
            r.src_ref = normalise_allele(s["ref"])
            r.src_alt = normalise_allele(s["alt"])
            if not r.pos:
                r.g_verdict = "error"
            elif (r.chrom == r.src_chrom and r.pos == r.src_pos
                  and r.ref == r.src_ref and r.alt == r.src_alt):
                r.g_verdict = "concordant"
            else:
                r.g_verdict = "discordant"

        bad = (
            not r.parsed
            or r.ref_check in ("mismatch", "error")
            or not r.g_hgvs
            or r.p_verdict == "discordant"
            or r.g_verdict == "discordant"
        )
        r.verdict = "discordant" if bad else "concordant"
        if not r.parsed or not r.g_hgvs:
            r.verdict = "unresolved"
        results.append(r)

    # -- VariantValidator pass ---------------------------------------------
    todo = [r for r in results if args.vv_all or (args.vv_recheck and r.verdict != "concordant")]
    if todo:
        import requests
        session = requests.Session()
        print(f"[info] VariantValidator second opinion on {len(todo)} record(s)")
        last = 0.0
        for r in tqdm(todo, desc="VariantValidator"):
            gap = VV_MIN_INTERVAL_S - (time.time() - last)
            if gap > 0:
                time.sleep(gap)
            payload = vv_lookup(r.hgvs_c_input or r.c_change, args.tx, args.assembly, session)
            last = time.time()
            apply_vv(r, payload, args.assembly)

    # -- outputs -----------------------------------------------------------
    out = pd.DataFrame([asdict(r) for r in results])
    out["notes"] = out["notes"].apply(lambda v: "; ".join(v) if isinstance(v, list) else v)
    t6 = os.path.join(args.out_dir, "table_S6_reprojection.tsv")
    out.to_csv(t6, sep="\t", index=False)

    errs = out[out["verdict"] != "concordant"]
    errs.to_csv(os.path.join(args.out_dir, "validation_errors.tsv"), sep="\t", index=False)

    n = len(out)
    def pct(k):
        return f"{k} / {n} ({100.0 * k / n:.2f}%)" if n else "0 / 0"

    n_parsed = int(out["parsed"].sum())
    n_refok = int((out["ref_check"] == "ok").sum())
    n_g = int((out["g_hgvs"] != "").sum())
    n_p = int((out["p_hgvs"] != "").sum())
    n_pconc = int((out["p_verdict"] == "concordant").sum())
    n_pdisc = int((out["p_verdict"] == "discordant").sum())
    n_gconc = int((out["g_verdict"] == "concordant").sum())
    n_gdisc = int((out["g_verdict"] == "discordant").sum())
    n_indel = int(out["is_indel"].sum())
    n_indel_p = int(((out["is_indel"]) & (out["p_hgvs"] != "")).sum())

    summary = f"""# Independent re-projection of the harmonised GLA variant table

Generated {datetime.now(timezone.utc).isoformat(timespec="seconds")}

Toolchain: biocommons/hgvs {V.hgvs_version}; UTA {V.uta_schema}; assembly
{args.assembly}; transcript {args.tx}; alignment method splign.

| Check | Result |
|---|---|
| Unique coding-level descriptors | {n} |
| Parsed as valid HGVS | {pct(n_parsed)} |
| Reference allele agrees with transcript sequence | {pct(n_refok)} |
| Projected to {args.assembly} | {pct(n_g)} |
| Protein consequence independently derived | {pct(n_p)} |
| of which indels | {n_indel_p} / {n_indel} |
| Protein consequence concordant with table | {pct(n_pconc)} |
| Protein consequence discordant with table | {pct(n_pdisc)} |
| Genomic coordinates concordant with source | {pct(n_gconc)} |
| Genomic coordinates discordant with source | {pct(n_gdisc)} |

Sentence for Section 2.2 (fill the bracketed values from the table above):

> Concordance was {n_gconc}/{n_gconc + n_gdisc} at the genomic level and
> {n_pconc}/{n_pconc + n_pdisc} at the protein level.

Records that are not concordant are in `validation_errors.tsv` and must be
resolved individually before the numbers above are quoted.
"""
    with open(os.path.join(args.out_dir, "validation_summary.md"), "w") as fh:
        fh.write(summary)

    prov = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "hgvs_version": V.hgvs_version,
        "uta_schema": V.uta_schema,
        "uta_db_url_env_set": bool(os.environ.get("UTA_DB_URL")),
        "seqrepo_dir": os.environ.get("HGVS_SEQREPO_DIR", ""),
        "seqrepo_url": os.environ.get("HGVS_SEQREPO_URL", ""),
        "transcript": args.tx,
        "gla_transcripts_in_uta": V.available_tx,
        "assembly": args.assembly,
        "table": os.path.abspath(args.table),
        "source_coords": os.path.abspath(args.source_coords) if args.source_coords else None,
        "n_descriptors": n,
        "vv_recheck": bool(args.vv_recheck or args.vv_all),
        "python": sys.version,
    }
    with open(os.path.join(args.out_dir, "run_provenance.json"), "w") as fh:
        json.dump(prov, fh, indent=2)

    print(summary)
    if cache is not None:
        print(f"[info] {cache.report()}")
    print(f"[info] wrote {t6}")
    return 0 if len(errs) == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
