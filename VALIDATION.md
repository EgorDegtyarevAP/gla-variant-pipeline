# Independent validation and review-response computations

Two scripts added in response to review. Neither touches the main pipeline;
both are read-only with respect to it and write only into their own output
directory, so the published results remain reproducible as they stand.

## Installing

`hgvs` declares `biocommons.seqrepo` as a dependency, which requires `pysam`.
`pysam` has **no Windows wheels at all** and no wheel for a Python version
newer than the ones its release targets, so pip falls back to a source build
and fails in *Getting requirements to build wheel*. `hgvs` imports
`biocommons.seqrepo` lazily, and only when `HGVS_SEQREPO_DIR` or
`HGVS_SEQREPO_URL` is set, so on the default sequence route neither package is
needed. The next dependency to fail would be `psycopg2`, whose source build
needs the PostgreSQL client headers; `psycopg2-binary` avoids that.

### Route A — no pysam, any OS including Windows (recommended)

    ./install_validation_env.sh            # or, by hand:
    pip install -r requirements-validation.txt
    pip install --no-deps "hgvs>=1.5.4"

PowerShell:

    python -m venv .venv-validation; .\.venv-validation\Scripts\Activate.ps1
    pip install -r requirements-validation.txt
    pip install --no-deps "hgvs>=1.5.4"

Leave `HGVS_SEQREPO_DIR` and `HGVS_SEQREPO_URL` **unset** on this route:
sequences then come from NCBI through `bioutils`, and `--seq-cache` (on by
default) fetches each accession once into a padded window on disk and serves
every later slice locally, so a re-run needs no sequence network at all.

### Route B — local SeqRepo (faster, fully reproducible, ~15 GB; POSIX only)

Needs `pysam`, so Linux, macOS, or WSL2 on Windows, and a Python version with a
pysam wheel — 3.12 is a safe choice.

    uv venv --python 3.12 .venv && . .venv/bin/activate   # or python3.12 -m venv
    pip install "hgvs>=1.5.4" biocommons.seqrepo seqrepo psycopg2-binary \
                bioutils requests pandas tqdm scipy statsmodels biopython
    seqrepo -r /usr/local/share/seqrepo pull
    export HGVS_SEQREPO_DIR=/usr/local/share/seqrepo/2024-02-20

### UTA, on either route

    export UTA_DB_URL=postgresql://anonymous:anonymous@uta.biocommons.org/uta/uta_20210129

Both routes need outbound access to `uta.biocommons.org:5432`, which
institutional networks often block. Check first:

    python -c "import socket; socket.create_connection(('uta.biocommons.org',5432),10); print('UTA reachable')"

If it is blocked, run UTA locally and repoint the URL:

    docker run -d --name uta -p 5432:5432 biocommons/uta:uta_20210129
    export UTA_DB_URL=postgresql://anonymous:anonymous@localhost/uta/uta_20210129

The UTA release and the transcript version actually used are recorded in
`run_provenance.json`, which is what the Methods should cite.

---

## 1. `validate_hgvs.py` — independent re-projection of the harmonised table

**What it answers.** Two steps of the harmonisation were not independent of the
input databases: records given only as genomic coordinates were placed on the
transcript using the correspondence reported by the source itself, and protein
consequences of indels were carried over from the source rather than derived.

**How.** A toolchain that shares no code and no coordinate tables with the main
pipeline: `biocommons/hgvs` for parsing, validation and normalisation, UTA for
the transcript/genome alignment, SeqRepo for the reference sequences, and the
VariantValidator REST API as a second opinion on anything discordant. For every
coding-level descriptor it reports syntactic validity, agreement of the
reference allele with the actual transcript sequence, the GRCh38 projection,
and an independently derived protein consequence — indels included.

**Which table to feed it.** The input must be the harmonised table the
manuscript reports as Supplementary Table S1 — the table produced at the *end*
of the pipeline, after the multi-locus exclusion list has been applied. In the
repository layout that is `data/processed/variants_master.csv`, not an
intermediate merge under `data/interim/`; `MANUSCRIPT.md` maps Table S1 to the
file that actually backs it. An intermediate table would give a concordance
denominator that does not match the published one, which is exactly the kind of
discrepancy a reviewer checks. The script therefore counts the unique
coding-level descriptors and warns if the total is not 3505
(`--expect-descriptors`, 0 to disable).

Acceptance check before running the full validation — the input should
reproduce all three published counts:

    python - <<'EOF'
    import pandas as pd, re
    df = pd.read_csv("data/processed/variants_master.csv", dtype=str).fillna("")
    cc = df["c.change"].str.strip()
    print("unique coding-level changes:", cc.nunique(), "(expected 3505)")
    print("SNV pattern:", cc.str.fullmatch(r"c\.[*\-+0-9_]+[ACGT]>[ACGT]").sum(),
          "(2440 SNVs were reference-checked)")
    print("ClinVar P/LP:", df["clinical_significance"].str.contains("athogenic").sum(),
          "(expected 1109)")
    EOF

**Genomic coordinates.** `variants_master.csv` carries coding-level descriptors;
the genomic coordinates as gnomAD reported them live in the raw export under
`data/raw/`. Pass that file as `--source-coords` (columns
`c.change,chrom,pos,ref,alt`) — without it the run still checks the reference
allele and the protein consequence, but the independence of the *mapping*, which
is the point of review comment 9, stays unverified.

**Run.**

    # whole table, local projection
    python validate_hgvs.py \
      --table data/processed/GLA_harmonised.csv \
      --c-col "c.change" --p-col "p.change" \
      --out-dir results/validation

    # also compare against the genomic coordinates as the source reported them
    python validate_hgvs.py ... \
      --source-coords data/raw/gnomad_v4.1.1_GLA_coords.csv

    # second opinion on the discordant records only
    python validate_hgvs.py ... --vv-recheck

`--source-coords` expects `c.change,chrom,pos,ref,alt`, one row per descriptor.

**Why the whole table and not a sample.** The rate-limited step is the
VariantValidator web API, not the projection. `hgvs` fetches the transcript
alignment and the reference sequences once and then works locally, so the full
table costs minutes and no quota; the web API is used only as a second opinion
on the handful of records that come out discordant. A sample would leave the
validation incomplete for no saving.

**Outputs** (`--out-dir`)

| file | contents |
|---|---|
| `table_S6_reprojection.tsv` | Supplementary Table S6, one row per descriptor |
| `validation_summary.md` | the counts to quote in Section 2.2 |
| `validation_errors.tsv` | every non-concordant record, to resolve by hand |
| `run_provenance.json` | library versions, UTA release, parameters, timestamp |

Exit status is non-zero while any record is unresolved, so it can be wired into
CI.

**Note on protein comparison.** The harmonised table mixes one- and
three-letter codes, `*`/`Ter`, parenthesised and bare forms, and two
frameshift conventions (`p.V339fs*5`, `p.Val339fs`). Both sides are reduced to a
canonical form before comparison, and the frameshift extension length is
discarded: it is a downstream prediction, not part of the consequence, and the
sources report it inconsistently. Without this step the run would report
notational differences as discordance.

---

## 2. `supplementary_stats.py` — four review-response computations

    python supplementary_stats.py <subcommand> --help

### `vif` → Table S2 block
Variance inflation factors and the full Pearson/Spearman correlation matrices
of the GEE predictors. Pairwise correlation is not sufficient: a predictor can
be nearly a linear combination of two others while correlating only moderately
with each. Must be run on exactly the rows the model was fitted on (n = 1697).

    python supplementary_stats.py vif \
      --features results/model_design_matrix.csv \
      --columns rsa,ligand_distance,conservation,blosum62,ortholog_fraction \
      --out-dir results/supp

### `blockboot` → Table S2 block
Spearman correlation between positional conservation and pathogenic-variant
density, with a moving-block bootstrap and a circular block permutation.
Neighbouring residues share a domain, a secondary-structure element and, in the
active site, a functional role, so both series are autocorrelated and a test
over independent positions is anticonservative. The block length defaults to 20
residues, matching the window used for regional clustering.

    python supplementary_stats.py blockboot \
      --table results/positional_features.csv \
      --pos-col position --cons-col conservation --dens-col path_density \
      --out-dir results/supp

### `cpgnull` → Table S2 block
Enumerates every single-nucleotide substitution the CDS permits, classifies the
consequence and the CpG context from scratch, and reports the class-specific
null proportions at full precision alongside the exact two-sided binomial tests
recomputed from both the full-precision and the two-decimal values. This both
re-derives the 38/3870 enumeration independently of the pipeline and documents
why a test recomputed from a rounded null proportion can differ: the two-sided
exact p-value is a step function of that proportion.

    python supplementary_stats.py cpgnull \
      --cds data/raw/NM_000169.3_cds.fa \
      --observed data/processed/cpg_observed_counts.csv \
      --out-dir results/supp

`--observed` expects `label,class,k_observed,n_observed` with `class` in
`all_coding,missense,synonymous,nonsense`.

### `taxa` → Table S5
Recomputes Henikoff position-based weights and the conservation profile after
capping the number of sequences per taxonomic group, and reports the rank
correlation against the full retained set together with the AUC for
non-amenable versus amenable positions. Position-based weights reduce
compositional redundancy within an alignment column but carry no information
about the phylogeny and cannot undo the over-representation of a densely
sampled clade; capping is the direct check.

    python supplementary_stats.py taxa \
      --alignment data/raw/GLA_orthologues_aligned.fa \
      --taxonomy data/raw/GLA_orthologue_taxonomy.csv \
      --labels results/position_amenability_status.csv \
      --human-id ENSP00000218516 \
      --caps 5 10 20 --reps 20 \
      --out-dir results/supp

`--taxonomy` expects `seq_id,species,taxon_group`; `--labels` expects
`position,status` with `status` in `amenable,non_amenable`, numbered on the
human sequence.

---

## Mapping to the review

| Review point | Addressed by |
|---|---|
| Coordinate mapping not independent of the source | `validate_hgvs.py` |
| Open-source harmonisation tools (hgvs, VariantValidator) not used | `validate_hgvs.py` |
| Indel protein consequences not recomputed | `validate_hgvs.py`, §2.2 wording |
| Validation covers SNVs only | `validate_hgvs.py`, §2.2 wording |
| Equal-probability CpG null | `cpgnull`, §2.4 and §7.5 wording |
| Binomial assumes equal CpG probabilities | §2.4 (Poisson-binomial note), §7.5 |
| p = 0.19 vs 0.263 | `cpgnull` (side-by-side full-precision and rounded) |
| Henikoff weights and phylogenetic redundancy | `taxa`, §2.6 and §7.5 wording |
| Species list and taxonomic composition | `taxa` (`S3_taxon_group_summary.csv`), Table S3 |
| Dependence on degree of relatedness | `taxa` |
| Multicollinearity of the features | `vif` |
| Independence of positions / very small p-values | `blockboot`, §3.4 and §7.5 wording |
| GEE covariance specification | §2.7 wording (confirm `cov_type` in code) |
| Permutation scheme undocumented | §2.7 rewrite (fill from the implementation) |
| Standardisation unit | §2.7 wording |
| `density` undefined at point of use | §3.4 wording |
