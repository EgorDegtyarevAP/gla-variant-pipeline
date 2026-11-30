#!/usr/bin/env python3
"""
Stage 8b. Resolve the orthologue alignment's Ensembl protein IDs to species
names and taxonomic groups, from Ensembl itself.

IN:  raw/<alignment from config.yaml>; results/tables/conservation_qc_weights.csv
OUT: results/tables/conservation_taxonomy.csv
     results/tables/conservation_taxon_summary.csv
     results/tables/conservation_taxonomy_table.csv
     results/tables/ensembl_cache.json

Requires network access to rest.ensembl.org. This is the only stage in the
pipeline that does, which is why it is separate from stage 8.

Why
---
The alignment headers carry Ensembl protein stable IDs and a four-letter
abbreviation (`ENSMLUP00000003963_Mluc`), neither of which is a species name.
Review asked for the taxonomic composition of the retained set, and that must
come from the database rather than from guesswork: every name and every clade
below is read from Ensembl's own records, which take their taxonomy from NCBI.

What it does
------------
1. POST /lookup/id in batches -> the production name of the species each
   protein ID belongs to.
2. GET /info/genomes/{species} -> scientific name, display (common) name,
   NCBI taxonomy id, Ensembl division.
3. GET /taxonomy/classification/{taxid} -> the full lineage, from which the
   taxonomic group is taken as the first clade of the lineage that appears in
   GROUP_PRIORITY below. Nothing is inferred: if no listed clade occurs in the
   lineage, the group is reported as "unassigned" and the lineage is still
   written out so it can be labelled by hand.
4. Writes one row per input sequence, plus a per-group summary, plus a merged
   Table S3 if the quality-control table is supplied.

Responses are cached on disk, so a second run needs no network and the result
is reproducible.

Install
-------
    pip install requests pandas

Usage
-----
    python scripts/16_fetch_ensembl_taxonomy.py

Every path has a default taken from config.yaml and the repository layout, so
the stage normally needs no arguments. Run scripts/15_review_response.py first,
because the QC table it joins onto is written there.

    # non-vertebrate IDs (Ciona and the like) live in a different division;
    # the script retries those against the Ensembl Genomes endpoint automatically.

Outputs
-------
    S3_taxonomy.csv              one row per sequence: ids, names, taxid, group, lineage
    S3_taxon_group_summary.csv   sequences per group, split by kept/dropped
    S3_table_final.csv           the QC table joined to the names (if --qc-table given)
    ensembl_cache.json           raw API responses, for reproducibility
"""

from __future__ import annotations

import pathlib
import sys


def _find_repo_src(start: pathlib.Path):
    """Locate the repository's src/ directory by walking up from this file.

    The script normally lives in <repo>/scripts/, but it also has to work when
    it has been copied somewhere else: rather than assuming a fixed depth, look
    upwards for a directory containing src/gla/common.py, and also try the
    current working directory. Returns None if the repository is not found, in
    which case the script still runs on explicit paths.
    """
    candidates = list(start.resolve().parents) + [pathlib.Path.cwd().resolve()] \
        + list(pathlib.Path.cwd().resolve().parents)
    for base in candidates:
        if (base / "src" / "gla" / "common.py").is_file():
            return base / "src"
    return None


_SRC = _find_repo_src(pathlib.Path(__file__))
if _SRC is not None:
    sys.path.insert(0, str(_SRC))

import argparse
import json
import os
import re
import sys
import time
from collections import Counter, OrderedDict

REST_MAIN = "https://rest.ensembl.org"
REST_GENOMES = "https://rest.ensemblgenomes.org"
BATCH = 40           # /lookup/id accepts up to 1000, but small batches give
                     # visible progress and cache partial results on the way
MIN_INTERVAL = 0.08  # Ensembl allows ~15 requests/s; stay well under

# Ordered most specific first: the first lineage match wins, so Primates is
# reported rather than Mammalia for a primate. Names are NCBI clade names as
# Ensembl returns them.
GROUP_PRIORITY = [
    # placental mammal orders
    "Primates", "Rodentia", "Lagomorpha", "Chiroptera", "Carnivora",
    "Perissodactyla", "Artiodactyla", "Cetartiodactyla", "Eulipotyphla",
    "Scandentia", "Dermoptera", "Pholidota",
    # afrotherian and xenarthran orders, before their superorders
    "Proboscidea", "Sirenia", "Hyracoidea", "Macroscelidea", "Tubulidentata",
    "Afrosoricida", "Afrotheria",
    "Cingulata", "Pilosa", "Xenarthra",
    # non-placental mammals, most specific first
    "Marsupialia", "Metatheria", "Monotremata",
    "Mammalia",
    # other vertebrates
    "Aves", "Crocodylia", "Testudines", "Squamata", "Lepidosauria",
    "Sauropsida", "Amphibia",
    "Coelacanthiformes", "Dipnomorpha",
    "Actinopterygii", "Chondrichthyes",
    "Hyperoartia", "Petromyzontiformes", "Myxini", "Cyclostomata",
    "Vertebrata",
    # non-vertebrate chordates and outgroups
    "Tunicata", "Cephalochordata", "Chordata",
    "Echinodermata", "Arthropoda", "Nematoda", "Mollusca", "Cnidaria",
    "Metazoa", "Fungi", "Viridiplantae",
]


class Api:
    """Ensembl REST client: disk cache, rate limit, Retry-After handling."""

    def __init__(self, cache_path: str, verbose: bool = True):
        import requests

        self.s = requests.Session()
        self.s.headers.update({"Content-Type": "application/json",
                               "Accept": "application/json"})
        self.cache_path = cache_path
        self.cache = {}
        if os.path.exists(cache_path):
            try:
                with open(cache_path) as fh:
                    self.cache = json.load(fh)
            except Exception:  # noqa: BLE001
                self.cache = {}
        self.last = 0.0
        self.calls = 0
        self.verbose = verbose

    def _save(self):
        tmp = self.cache_path + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(self.cache, fh)
        os.replace(tmp, self.cache_path)

    def _wait(self):
        gap = MIN_INTERVAL - (time.time() - self.last)
        if gap > 0:
            time.sleep(gap)

    def _request(self, method, base, path, payload=None):
        url = base + path
        for attempt in range(5):
            self._wait()
            try:
                r = (self.s.get(url, timeout=60) if method == "GET"
                     else self.s.post(url, data=json.dumps(payload), timeout=90))
            except Exception as e:  # noqa: BLE001
                if attempt == 4:
                    return {"_error": f"{type(e).__name__}: {e}"}
                time.sleep(2 ** attempt)
                continue
            finally:
                self.last = time.time()
            self.calls += 1
            if r.status_code == 200:
                return r.json()
            if r.status_code == 429:
                time.sleep(float(r.headers.get("Retry-After", 2)) + 0.5)
                continue
            if r.status_code in (500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            return {"_error": f"HTTP {r.status_code}: {r.text[:200]}"}
        return {"_error": "exhausted retries"}

    def get(self, base, path):
        key = f"GET {base}{path}"
        if key in self.cache:
            return self.cache[key]
        out = self._request("GET", base, path)
        self.cache[key] = out
        self._save()
        return out

    def lookup_ids(self, ids, base=REST_MAIN):
        """POST /lookup/id, cached per id."""
        missing = [i for i in ids if f"LOOKUP {base} {i}" not in self.cache]
        for k in range(0, len(missing), BATCH):
            chunk = missing[k:k + BATCH]
            if self.verbose:
                print(f"    lookup {k + 1}-{k + len(chunk)} of {len(missing)} ...",
                      end="", flush=True)
            t0 = time.time()
            res = self._request("POST", base, "/lookup/id", {"ids": chunk})
            if self.verbose:
                note = " FAILED" if isinstance(res, dict) and "_error" in res else ""
                print(f" {time.time() - t0:.1f}s{note}", flush=True)
            if "_error" in res:
                for i in chunk:
                    self.cache[f"LOOKUP {base} {i}"] = res
            else:
                for i in chunk:
                    self.cache[f"LOOKUP {base} {i}"] = res.get(i) or {"_error": "not found"}
            self._save()
        return {i: self.cache[f"LOOKUP {base} {i}"] for i in ids}


def read_fasta_ids(path):
    ids = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].strip().split()[0])
    return ids


def split_header(h):
    """Split an alignment header into (stable id, species abbreviation).

    The abbreviation is the last underscore-separated token, so identifiers
    that themselves contain underscores or dots survive:
        ENSMLUP00000003963_Mluc/1-1296      -> ('ENSMLUP00000003963', 'Mluc')
        MGP_CAROLIEiJ_P0092679_Mcar/1-1263  -> ('MGP_CAROLIEiJ_P0092679', 'Mcar')
        R07B7.11.1_Cele/1-1353              -> ('R07B7.11.1', 'Cele')
        FBpp0079549_Dmel/1-1239             -> ('FBpp0079549', 'Dmel')
    """
    core = h.split("/")[0]
    if "_" in core:
        pid, code = core.rsplit("_", 1)
        if re.fullmatch(r"[A-Za-z]{3,6}", code) and pid:
            return pid, code
    return core, ""


def group_from_lineage(names):
    for clade in GROUP_PRIORITY:
        if clade in names:
            return clade
    return "unassigned"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignment", default="",
                    help="orthologue FASTA; defaults to the alignment named in config.yaml")
    ap.add_argument("--qc-table", default="",
                    help="QC csv to join onto; defaults to conservation_qc_weights.csv "
                         "in the output directory (written by scripts/15_review_response.py)")
    ap.add_argument("--out-dir", default="",
                    help="defaults to results/tables")
    ap.add_argument("--cache", default="", help="cache file (default <out-dir>/ensembl_cache.json)")
    args = ap.parse_args()

    import pandas as pd

    try:
        from gla.common import RAW, RESULTS, load_config
        repo_ok = True
    except ModuleNotFoundError:
        repo_ok = False
        if not args.alignment or not args.out_dir:
            print(
                "[fatal] the repository package `gla` was not found, so the default\n"
                "        paths cannot be resolved. `gla` is this repository's own\n"
                "        package, in src/gla/ -- it is not installed from PyPI.\n"
                "        Either put this script back in the repository, at\n"
                "            <repo>/scripts/16_fetch_ensembl_taxonomy.py\n"
                "        and run it from the repository root, or pass both paths\n"
                "        explicitly:\n"
                "            python 16_fetch_ensembl_taxonomy.py \\\n"
                "                --alignment data/raw/Human_GLA_orthologues.fa \\\n"
                "                --out-dir results/tables\n"
                f"        (looked for src/gla/common.py above {pathlib.Path(__file__).resolve()}\n"
                f"         and above {pathlib.Path.cwd().resolve()})",
                file=sys.stderr)
            return 2

    if repo_ok and not args.alignment:
        args.alignment = str(RAW / load_config()["conservation"]["alignment"])
    if repo_ok and not args.out_dir:
        args.out_dir = str(RESULTS / "tables")
    if not args.qc_table:
        cand = pathlib.Path(args.out_dir) / "conservation_qc_weights.csv"
        if cand.exists():
            args.qc_table = str(cand)
    os.makedirs(args.out_dir, exist_ok=True)
    cache = args.cache or os.path.join(args.out_dir, "ensembl_cache.json")
    api = Api(cache)

    # Preflight, advisory only. It must never abort the run: a raw socket does
    # not honour HTTP_PROXY/HTTPS_PROXY, so on a host behind a proxy the socket
    # fails while requests succeeds. The check therefore goes through the same
    # session the rest of the script uses, and a failure is a warning.
    ping = api.get(REST_MAIN, "/info/ping?")
    if isinstance(ping, dict) and ping.get("ping") == 1:
        print("[0] Ensembl REST reachable", flush=True)
    else:
        why = ping.get("_error", ping) if isinstance(ping, dict) else ping
        print(f"[0] warning: the reachability probe did not succeed ({why}).\n"
              f"    Continuing anyway -- the probe is advisory. If every request "
              f"below also fails,\n"
              f"    the host has no route to rest.ensembl.org: run this stage on a "
              f"networked machine,\n"
              f"    then commit results/tables/conservation_taxonomy*.csv and "
              f"ensembl_cache.json.", file=sys.stderr, flush=True)
        api.cache.pop("GET " + REST_MAIN + "/info/ping?", None)

    headers = read_fasta_ids(args.alignment)
    parsed = [(h,) + split_header(h) for h in headers]
    prot_ids = [p[1] for p in parsed]
    print(f"[1] {len(headers)} sequences, {len(set(prot_ids))} distinct protein IDs",
          flush=True)
    non_ens = sorted({p for p in prot_ids if not p.startswith("ENS")})
    if non_ens:
        print(f"[1] {len(non_ens)} identifier(s) are not Ensembl stable IDs and "
              f"come from another database (WormBase, FlyBase, the Mouse Genomes "
              f"Project): {', '.join(non_ens[:6])}"
              f"{' ...' if len(non_ens) > 6 else ''}.\n"
              f"    These are retried on the Ensembl Genomes endpoint; any that "
              f"stay unresolved are reported at the end and need a manual label.")

    print(f"[2] resolving protein IDs to species (vertebrate division), "
          f"{BATCH} per request", flush=True)
    look = api.lookup_ids(sorted(set(prot_ids)))
    unresolved = [i for i, v in look.items() if not isinstance(v, dict) or "species" not in v]
    if unresolved:
        print(f"[2] {len(unresolved)} unresolved on the main division; retrying on Ensembl Genomes")
        look2 = api.lookup_ids(sorted(unresolved), base=REST_GENOMES)
        for i, v in look2.items():
            if isinstance(v, dict) and "species" in v:
                look[i] = v
    still = [i for i, v in look.items() if not isinstance(v, dict) or "species" not in v]
    if still:
        print(f"[2] still unresolved: {len(still)} -> {still[:6]}")

    species = sorted({v["species"] for v in look.values()
                      if isinstance(v, dict) and "species" in v})
    print(f"[3] {len(species)} distinct species; fetching genome records and lineages")

    info, lineage, name_src = {}, {}, {}
    for n, sp in enumerate(species, 1):
        rec = api.get(REST_MAIN, f"/info/genomes/{sp}?")
        if not isinstance(rec, dict) or "_error" in rec:
            rec = api.get(REST_GENOMES, f"/info/genomes/{sp}?")
        if not isinstance(rec, dict) or "_error" in rec:
            rec = {}
        info[sp] = rec
        name_src[sp] = "info/genomes" if rec.get("scientific_name") else ""

        taxid = rec.get("taxonomy_id")
        sci = rec.get("scientific_name", "")

        # Fallback 1: the production name is Ensembl's own species identifier,
        # so reformatting it is not a guess, only a change of case. Flagged in
        # the output so the provenance of every name is explicit.
        if not sci:
            sci = sp.replace("_", " ").strip().capitalize()
            rec["scientific_name"] = sci
            name_src[sp] = "production_name (reformatted)"

        # Fallback 2: resolve the taxon id from the name when the genome record
        # carried none, so the lineage can still be fetched.
        if not taxid and sci:
            tx = api.get(REST_MAIN, f"/taxonomy/id/{sci.replace(' ', '%20')}?")
            if isinstance(tx, dict) and tx.get("id"):
                taxid = tx["id"]
                rec["taxonomy_id"] = taxid

        if taxid:
            cl = api.get(REST_MAIN, f"/taxonomy/classification/{taxid}?")
            if isinstance(cl, dict) and "_error" in cl:
                cl = api.get(REST_GENOMES, f"/taxonomy/classification/{taxid}?")
            lineage[sp] = cl if isinstance(cl, list) else []
        else:
            lineage[sp] = []
        if n % 10 == 0 or n == len(species):
            print(f"    {n}/{len(species)} species", flush=True)

    rows = []
    for header, pid, code in parsed:
        lk = look.get(pid, {})
        sp = lk.get("species", "") if isinstance(lk, dict) else ""
        rec = info.get(sp, {}) or {}
        lin = lineage.get(sp, []) or []
        names = [d.get("name", "") for d in lin if isinstance(d, dict)]
        rows.append(OrderedDict(
            seq_id=header,
            ensembl_protein_id=pid,
            species_code=code,
            production_name=sp,
            scientific_name=rec.get("scientific_name", ""),
            common_name=rec.get("display_name", ""),
            taxonomy_id=rec.get("taxonomy_id", ""),
            ensembl_division=rec.get("division", ""),
            assembly=rec.get("assembly_name", ""),
            taxon_group=group_from_lineage(names),
            lineage="; ".join(reversed(names)),
            name_source=name_src.get(sp, ""),
        ))
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(args.out_dir, "conservation_taxonomy.csv"), index=False)

    missing_name = int((T.scientific_name == "").sum())
    unassigned = int((T.taxon_group == "unassigned").sum())
    print(f"\n[4] resolved {len(T) - missing_name}/{len(T)} scientific names; "
          f"{unassigned} sequence(s) without a listed clade")
    if unassigned:
        print("    lineages needing a manual label:")
        for _, r in T[T.taxon_group == "unassigned"].iterrows():
            print(f"      {r.seq_id}: {r.lineage[:110]}")

    summary = T.groupby("taxon_group").size().rename("n_sequences").reset_index()
    if args.qc_table:
        Q = pd.read_csv(args.qc_table)
        key = "id" if "id" in Q.columns else Q.columns[0]
        F = Q.merge(T, left_on=key, right_on="seq_id", how="left")
        front = ["seq_id", "ensembl_protein_id", "scientific_name", "common_name",
                 "taxon_group", "taxonomy_id"]
        cols = front + [c for c in F.columns if c not in front + ["id"]]
        F[[c for c in cols if c in F.columns]].to_csv(
            os.path.join(args.out_dir, "conservation_taxonomy_table.csv"), index=False)
        if "status" in F.columns:
            summary = (F.assign(kept=F.status.eq("kept"))
                       .groupby("taxon_group")
                       .agg(n_input=("seq_id", "size"), n_kept=("kept", "sum"))
                       .reset_index()
                       .sort_values("n_kept", ascending=False))
        print(f"[5] wrote conservation_taxonomy_table.csv ({len(F)} rows)")

    summary.to_csv(os.path.join(args.out_dir, "conservation_taxon_summary.csv"), index=False)
    print("\n[6] composition")
    print(summary.to_string(index=False))
    print(f"\n[done] {api.calls} API call(s); responses cached in {cache}")
    print("Sentence for Section 2.6 / Table S3: report the kept counts per group "
          "from the table above.")
    return 0


def _run():
    """Run main(), but never let a crash vanish with the terminal window.

    Any traceback is written next to this script as stage8b_error.log before it
    is re-printed, so the error survives a console that closes on exit.
    """
    import pathlib
    import traceback

    log = pathlib.Path(__file__).with_name("stage8b_error.log")
    try:
        rc = main()
    except SystemExit:
        raise
    except BaseException:
        tb = traceback.format_exc()
        try:
            log.write_text(tb, encoding="utf-8")
        except Exception:  # noqa: BLE001
            pass
        sys.stderr.write(tb)
        sys.stderr.write(f"\n[the traceback above was also written to {log}]\n")
        sys.stderr.flush()
        return 1
    if rc:
        sys.stderr.write(f"\n[exited with status {rc}; if a message is missing, "
                         f"re-run redirecting output: "
                         f"python {pathlib.Path(__file__).name} > stage8b.log 2>&1]\n")
    return rc


if __name__ == "__main__":
    sys.exit(_run())
