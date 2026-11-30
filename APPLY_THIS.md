# Repository update — review round 2

Unzip over the repository root. Nothing is deleted; five existing files are replaced, the rest are
new.

    cd path\to\gla-variant-pipeline
    tar -xf gla-variant-pipeline-update-2026-11-17.zip
    git status

## New

    scripts/15_review_response.py        stage 8  — the four review computations
    scripts/16_fetch_ensembl_taxonomy.py stage 8b — species names from Ensembl (needs network)
    validation/                          independent re-projection tooling (NOT run)

    results/tables/stats_I_multicollinearity.csv          VIF and tolerance per predictor
    results/tables/stats_I_feature_correlation_rerun.csv  Spearman matrix on the fitted rows
    results/tables/stats_I_block_bootstrap.json           dependence-aware interval for rho
    results/tables/stats_J_redundancy_sensitivity.csv     redundancy capping (Table S5)
    results/tables/stats_K_cpg_null_enumerated.csv        CpG null, enumerated independently
    results/tables/stats_K_cpg_precision.csv              every CpG test at both precisions
    results/tables/conservation_qc_weights.csv            orthologue QC plus Henikoff weights
    results/tables/conservation_taxonomy_raw_ensembl.csv  raw stage-8b output
    results/tables/conservation_taxonomy_table.csv        QC joined to species and clade (Table S3)
    results/tables/conservation_taxon_summary.csv         composition per taxonomic group
    results/tables/stats_review_response_report.json      provenance of every number above

## Replaced

    Makefile        + stage8 (added to `all`) and stage8b (excluded: needs network)
    README.md       + Zenodo DOI; stages 8 and 8b in both tables; a note on validation/
    MANUSCRIPT.md   + supplementary-table mapping, review-response section, archive section
    LOG.md          + the 2026-11-17 entry (see the note below)

## LOG.md was missing and is restored

`LOG.md` is present in `File_S1` of the 9 November supplementary package but was absent from the
GitHub snapshot used for this round, while `README.md` and `MANUSCRIPT.md` both reference it. The
copy here is that file with the 2026-11-17 entry appended. **Check before committing** whether the
version already on the default branch is newer than the one restored here; if it is, append only
the final section rather than overwriting.

## Stage 8 is also a regression test

Before computing anything new it asserts, against the committed tables, that the GEE sample is
1697 substitutions over 385 positions, that the GEE coefficients match
`stats_G_gee_amenability.csv`, that the conservation AUC matches `stats_A3_conservation.csv`, that
the conservation/density Spearman rho matches `stats_F_conservation_summary.csv`, and that all six
CpG p-values match `cpg_enrichment.csv`. It raises rather than writing output if any of them
drifts.

    make stage8       # ~3 min, no network
    make stage8b      # needs outbound HTTPS to rest.ensembl.org; commit ensembl_cache.json too

`pytest -q tests` → 57 passed, unchanged.

## Two corrections this round traced to the manuscript

1. **QIC transposed.** The submitted draft reported 1,641 for the expanded model and 1,434 for the
   structural-only model, which reversed the model-selection conclusion. The pipeline output is
   the other way round (`stats_G_model_comparison.csv`: `QIC_full` 1433.50, `QIC_structure_only`
   1640.79), and `LOG.md` of 9 November already recorded "QIC 1641 -> 1434". The manuscript has
   been corrected; no code change was needed.
2. **Indel protein consequences.** The Methods stated that the pipeline recomputes the protein
   consequence of every record. `_cds_annotation()` does so for SNVs only; indels keep the
   source-reported annotation and are classed by nucleotide-level length rules. The manuscript now
   says so. No code change was made — the code is correct, the description was not.

## Stale reference to fix at your convenience

`LOG.md` (entry of 9 November) calls the DynaMut2 input list "Table S5". Table S5 is now the
redundancy-sensitivity table. The DynaMut2 list is not part of the current supplementary package.

## Suggested commit

    git add scripts/15_review_response.py scripts/16_fetch_ensembl_taxonomy.py validation \
            Makefile README.md MANUSCRIPT.md LOG.md results/tables
    git commit -F- <<'MSG'
    Add stage 8 (review response) and stage 8b (Ensembl taxonomy)

    Stage 8 adds the four computations requested at the second review round and
    re-checks the published ones first, failing if any has drifted:

    - variance inflation factors and the condition number for the GEE
      predictors, since pairwise correlations cannot establish the absence of
      collinearity (max VIF 2.02, condition number 2.61);
    - positional conservation recomputed with the orthologues capped per
      identity cluster, because Henikoff position-based weights reduce
      compositional redundancy within a column but are not a phylogenetic
      correction (rho 0.922-0.999 against the full set, AUC 0.725-0.757 against
      0.754; effective number of sequences 123.8 of 177);
    - a moving-block bootstrap and a circular block permutation for the
      conservation/pathogenic-density correlation, whose nominal p-value
      assumes independent positions (rho 0.637, CI95 0.578-0.694, p <= 1.0e-4);
    - the coding substitution space re-enumerated independently of stage 3,
      with every CpG test recomputed at full and at two-decimal precision.

    Stage 8b resolves the alignment's stable identifiers to species names and
    clades through the Ensembl REST API. It is excluded from `make all` because
    it is the only stage needing network access; its responses are cached and
    committed. The retained set is 90 mammals, 59 ray-finned fishes, 12 birds,
    12 non-avian reptiles, 2 amphibians, the coelacanth and the sea lamprey,
    which corrects the earlier "densely sampled among mammals" rationale.

    validation/ holds an independent re-projection of the harmonised table
    through biocommons/hgvs, UTA and VariantValidator. It is not part of the
    pipeline and has not been run; Section 6.5 of the manuscript states the
    limitation instead.

    LOG.md restored (absent from the snapshot, referenced by README and
    MANUSCRIPT) with the 2026-11-17 entry appended.
    MSG

## Zenodo

Concept DOI https://doi.org/10.5281/zenodo.24077498 is now cited in `README.md`, `MANUSCRIPT.md`
and the manuscript's data availability statement. Deposit a new version from the tagged commit so
that the version DOI matches the analyses reported, and make sure the deposit carries the raw
inputs where licences permit, `scripts/`, `src/`, `tests/`, `validation/`, `config.yaml`,
`environment.yml`, `results/tables/` and `LOG.md`.
