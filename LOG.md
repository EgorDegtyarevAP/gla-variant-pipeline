# LOG (versions, download dates, decisions)
- 2026-10-21: pipeline rebuilt from raw data; legacy GLA_final_merged_v2.csv is NOT used as input (only as a cross-check of the new master table).
- 2026-10-26: stages 1-2 implemented. Inputs: ClinVar export (1990 rows; ClinVar release/date NOT recorded), gnomAD v4.1.1 export (2026-09-11), Amicus Galafold table (version/date NOT recorded; assay + thresholds not in file), 17 ClinVar genomic-only names.
- Decision: gnomAD canonical transcript ENST00000218516.4 assumed = NM_000169.3 (MANE Select) - verify.
- Decision: Amicus rows with "or" alternatives expanded to one row per nucleotide change; the 69 rows on the user's exclusion list are not merged (kept in results/tables/excluded_or_unresolved.csv).
- Decision: Amicus-absent variants get amenability NA (not non_amenable).
- Open: gnomAD lists 9 ClinVar IDs (incl. c.937G>T, c.335G>A) that are missing from the ClinVar export -> re-export from full ClinVar.
- Open: NM_000169 sequence + PDB 3GXT/3GXP needed for stages 3-4 (sandbox has no access to NCBI/Ensembl/RCSB).
- 2026-10-26: NM_000169.3 (GenBank, 10-SEP-2026, MANE Select, matches ENST00000218516.4) and PDB 3GXT (2.7 A, hDGJ complex, chains A/B) supplied. Verified: CDS translation == GenBank translation; exon ends == IVS table; 2440/2440 SNV reference bases match; protein effects computed from the CDS agree with all three sources for SNVs (2 indel notation conflicts remain).
- Decision: CpG sample for level 1 = gnomAD PASS and ClinVar P/LP CDS SNVs only (Amicus-only variants were chosen for in-vitro testing, not observed in nature).
- Decision: RSA from SASA of protein atoms only (Shrake-Rupley, probe 1.4 A, 200 points) on the A+B dimer; maxASA = Tien et al. 2013 (verify). Active site = within 4.5 A of bound ligand (D170 and D231 come out at 3.0 / 2.8 A).
- Open: DDG (DynaMut2, 1724 unique protein changes in results/ddg_input_dynamut2.csv; check batch size limit and sign convention); ortholog FASTA for stage 5; statistics must handle many substitutions per position (pseudo-replication).
- 2026-10-26: stage 6 (levels 1-2) implemented. Units: S_amen collapsed to unique protein change (1808; no status conflicts) with position-clustered permutation; positions for B; windows (20 aa) for E. Seed/permutations in config.yaml. BH within each table.
- 2026-10-26: stage 7 figures 1-4 (matplotlib; palette slots 1-3 validated with --pairs all, contrast WARN for aqua handled by direct labels + legends). fig5 PyMOL script generated, untested.
- 2026-10-26: stage 5 (level 3). Input Human_GLA_orthologues.fa (source/release NOT recorded; Ensembl-style IDs). Filters: coverage >= 0.80, identity to human >= 0.55 (rationale from memory, verify), one sequence per species; 198 -> 177 kept. Positions valid if weighted non-gap >= 0.70 (410/429). Conservation = 1 - H/log2(20) with Henikoff weights (deviation from the earlier 'unweighted' plan: dense mammal sampling; unweighted version is saved and agrees, Spearman 0.99).
- 2026-10-26: level-3 statistics (tables A3, B3, F) and fig5_conservation; conservation track added to fig1; PyMOL script renamed fig6_structure.pml. Stage 5 added to `make all`.
- Open: sensitivity at identity threshold 0.4 not yet run; domain boundaries; DDG.

## 2026-11-09 — reviewer round: reporting fix and two added analyses

- `src/gla/cpg.py`: added `n_cpg_ts_expected = n_obs * p_exp`, derived from the same class-specific
  null proportion used by the test, plus an assertion that the printed expectation and the tested
  null cannot diverge. The manuscript had carried expected counts of 2.2 / 1.0 / 5.8 / 1.1 for the
  four class-specific rows, computed by hand from the overall 0.98%; the correct values under the
  class-specific proportions (missense 0.8772%, synonymous 1.1016%, nonsense 2.1622%) are
  2.0 / 1.2 / 5.2 / 2.4. Folds and p values in the pipeline were already correct and are unchanged.
- `src/gla/cpg.py`: added `power_fold()` and `mde_fold()` (exact binomial), and the columns
  `mde_fold_80pct_power` and `power_at_observed_fold` to `cpg_enrichment.csv`. The clinical
  comparisons reach 80% power only from x2.28 (all CDS SNVs), x2.40 (missense) and x3.23 (nonsense);
  power against the population-sized x7.6 exceeds 0.99.
- `scripts/13_multivariable.py` (new, stage 6b): logistic GEE for amenability clustered on residue,
  exchangeable working correlation, 1697 changes at 385 positions. Distance to ligand loses its
  association once burial and active-site membership are in the model (OR 0.95, p = 0.66);
  conservation, BLOSUM62 and the alternative-residue term add over the structural model
  (Wald chi2 119.6, df 3; QIC 1641 -> 1434). Outputs `stats_G_*`.
- `scripts/14_active_site_sensitivity.py` (new, stage 6c): active-site category recomputed at
  3.5 / 4.5 / 6.0 A (10 / 15 / 20 residues). Non-amenable share among active-site P/LP missense with
  a status is 100% (31/31), 97.6% (41/42) and 98.1% (52/53); direction and significance unchanged.
  Outputs `stats_H_active_site_sensitivity.csv`.
- `dist_ligand` verified independently against `data/raw/3GXT.cif`: agreement is exact (0.000 A) for
  every residue within 8 A of the ligand; D170 3.00 A, D231 2.81 A.
- `environment.yml`: pinned `statsmodels=0.15.0`. `Makefile`: new target `stage6b`.
- Manuscript: thermodynamic stability (ddG) dropped from the claimed scope; Section 2.5 renamed and
  states explicitly that no stability calculation was performed. `scripts/08_ddg.py` is retained,
  but it only prepares the submission list (Table S5) and computes nothing.
- Full pipeline rerun end to end on this date; all manuscript figures reproduce unchanged.


## 2026-11-17 — review round 2 (A. Tarasova, A. Mazloum): stage 8

- `scripts/15_review_response.py` (new, stage 8). Runs inside the pipeline and asserts five
  published results before computing anything: GEE sample 1697 changes / 385 positions, GEE
  coefficients vs `stats_G_gee_amenability.csv`, conservation AUC vs `stats_A3_conservation.csv`,
  conservation/density Spearman rho vs `stats_F_conservation_summary.csv`, and all six CpG p-values
  vs `cpg_enrichment.csv`. It raises rather than writing output if any drifts, so it doubles as a
  regression test of the manuscript's numbers.
- Multicollinearity (`stats_I_multicollinearity.csv`): largest VIF 2.02 (positional conservation),
  condition number of the standardised design matrix 2.61. Pairwise correlation alone could not
  have established this.
- Henikoff weights read from the implementation, not from the earlier plan: summed over all 429
  codon columns (not only valid ones) and normalised to SUM one (not unit mean); the human row is
  excluded from the frequencies. Effective number of sequences 123.8 of 177 (70.0%); relative
  weights span 0.41-5.44.
- The 2026-10-26 rationale "dense mammal sampling" is WRONG and has been corrected in the
  manuscript. Species names resolved through the Ensembl REST API (stage 8b): the retained set is
  90 mammals, 59 ray-finned fishes, 12 birds, 12 non-avian reptiles, 2 amphibians, the coelacanth
  and the sea lamprey. Redundancy is concentrated in the 23 primates (median identity to human
  0.98; whole set 0.73). Mammals hold 50.8% of sequences but 41.8% of the weight.
- Redundancy capping (`stats_J_redundancy_sensitivity.csv`): orthologues clustered by pairwise
  identity; rho against the full set 0.999 / 0.995 / 0.974 / 0.922 at thresholds 0.95 / 0.90 /
  0.80 / 0.70, AUC 0.755 / 0.755 / 0.739 / 0.725 against 0.754. Removing the most-similar half
  leaves AUC 0.754. Closes the open item "sensitivity at identity threshold not yet run".
- Positional non-independence (`stats_I_block_bootstrap.json`): conservation vs P/LP density
  rho 0.637, moving-block bootstrap (20-residue blocks) CI95 0.578-0.694, circular block
  permutation p <= 1.0e-4 at 10,000 draws. The nominal 4.3e-48 assumes independent positions and
  is not a calibrated error rate.
- CpG space re-enumerated independently of stage 3 (`stats_K_*`): 38 of 3870 reproduced exactly.
  The independent enumeration gives 2859 possible missense substitutions against stage 3's 2850;
  the difference is exactly the three start-codon bases times three alternatives, which stage 3
  classifies as `start_lost`. No test is affected. Every CpG p-value reproduces; quoting the null
  proportion rounded to 2 dp moves the P/LP missense test from 0.188 to 0.263 because the
  two-sided exact test is a step function of the null proportion.
- `scripts/16_fetch_ensembl_taxonomy.py` (new, stage 8b): species names and clades from the
  Ensembl REST API. Only stage needing network, so excluded from `make all`; responses cached in
  `results/tables/ensembl_cache.json` and committed.
- `validation/`: independent re-projection of the harmonised table through biocommons/hgvs, UTA
  and VariantValidator, which would also re-derive indel protein consequences. NOT RUN (no route
  to UTA on port 5432 from the analysis host). Section 6.5 of the manuscript states the limitation
  instead of claiming the check.
- Manuscript corrections traced to this round: QIC values were transposed in the submitted draft
  (1641 / 1434 reversed), which reversed the model-selection conclusion; Methods claimed indel
  protein consequences were recomputed, which the code does not do; the dimer-interface row was
  reported without reconciling q = 0.021 against a bootstrap CI that includes zero.
- Open: `LOG.md` was present in File S1 of the 9 November package but absent from the GitHub
  snapshot used for this round; restored here. The reference to "Table S5" for the DynaMut2 input
  list is stale - Table S5 is now the redundancy-sensitivity table.
- Zenodo concept DOI recorded: https://doi.org/10.5281/zenodo.24077498
