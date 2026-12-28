# deltaQTL

**DELTA — Donor Effects Linked via Two-stage Analysis** maps dynamic
(context-dependent) eQTLs from single-cell RNA-seq.

* **Stage 1** fits a negative-binomial regression of each gene on a cell-context
  basis (e.g. pseudotime) *within every donor* (glmGamPoi), keeping the donor's
  coefficients Θ_d and their sampling covariance V_d.
* **Stage 2** estimates a between-donor covariance Σ per gene by REML under the
  null and locks it, screens all cis variants by GLS, and assigns gene-level
  p-values by adaptive donor permutation.

Every intermediate result is written to disk, and gene blocks run in parallel
on forked workers or as a SLURM job array.

## Installation

```r
# install.packages("remotes")
remotes::install_github("<github-user>/deltaQTL")
```

The `biocViews` field lets `remotes` resolve the Bioconductor dependency
(glmGamPoi) automatically. PLINK input additionally needs
`install.packages("BEDMatrix")`.

## Quick start (simulated data, about 10 seconds)

```r
library(deltaQTL)
sim <- delta_simulate(n_donors = 60, n_genes = 6, seed = 1)

res <- run_delta(sim$input, outdir = "delta_demo",
                 genotype = sim$genotype, covariates = sim$covariates,
                 ann = sim$ann,
                 settings = delta_settings(min_donors = 20))

res[, c("gene_id", "lead_dyn", "min_p_dyn", "p_perm_beta_dyn", "fdr_dyn")]
```

## Real data

### 1. Inputs

```r
library(deltaQTL)

# expression: raw counts + cell metadata (Seurat v4 or SingleCellExperiment)
e <- delta_from_sce(sce, donor_col = "individual")       # or delta_from_seurat()

# context: orthogonal polynomial basis on POOLED cells, unit per-cell SD
ctx <- delta_poly_basis(e$cell_meta$pseudotime, degree = 2)

# offset: log size factor from the FULL transcriptome, computed once
off <- delta_size_factors(full_counts)

x <- delta_input(e$counts[genes_to_test, ], e$cell_meta, donor_col = "individual",
                 context = ctx, offset = off,
                 cell_covar = c("nFeature_RNA", "percent.mt"))   # scaled by default

donor_cov <- read.table("donor_covariates.txt", header = TRUE, row.names = 1)
ann <- read.delim("gene_ann.txt")     # gene_id, chr, start, end (tss optional)
```

Genotypes can be a PLINK prefix with a literal `{chr}`, which is replaced by
each gene's chromosome, as in `"genotype_qc2/chr{chr}"`. Each fileset needs a
`.frq` file (`plink --bfile <prefix> --keep-allele-order --freq --out <prefix>`).
The counted allele is verified against it, so the dosage always counts
`effect_allele`. An in-memory matrix via `delta_genotype_matrix()` also works.

### 2. Set up the run directory

```r
delta_setup(x, outdir = "Bcell_run", genotype = "genotype_qc2/chr{chr}",
            covariates = donor_cov, ann = ann,
            settings = delta_settings(),   # defaults = OneK1K B-cell settings
            block_size = 500)
```

`block_size` is a memory knob. Stage 1 holds dense genes × cells matrices for
one block at a time, roughly 2 GB for 500 genes over 120k cells.

### 3. Run

```r
# SLURM: one array task per block
run_delta_parallel("Bcell_run", backend = "slurm",
                   slurm = delta_slurm_options(partition = "<partition>",
                                               account = "<account>",
                                               cpus_per_task = 8, mem = "16G",
                                               time = "12:00:00",
                                               max_concurrent = 20))

# or forked workers on one node
run_delta_parallel("Bcell_run", backend = "mclapply", workers = 4)
```

On SLURM, `cpus_per_task` becomes the number of forked gene workers inside each
block. Resubmitting the same command re-runs only what is unfinished: completed
stages are skipped, and an interrupted stage resumes from its last checkpointed
chunk of genes.

### 4. Monitor and collect

```r
delta_status("Bcell_run")              # stage completion per block
genes <- delta_collect("Bcell_run")    # gene table + BH FDR; writes delta_genes.tsv.gz
```

## Stages and stored output

| Stage | Output | Contents |
|---|---|---|
| setup | `config.rds`, `genes.rds`, `shards/` | settings, covariate design, annotation, genotype spec; gene → block map; sparse counts per block |
| `stage1` | `stage1/block_NNN.rds` | `delta_fit`: Θ (K1 × donors × genes), V_d, α, usable donor-gene pairs |
| `nulllock` | `nulllock/block_NNN.rds` | per-gene locked Σ, nuisance estimates, REML objective, convergence |
| `screen` | `sumstats/block_NNN_snps.rds` | nominal statistics for every gene × cis variant |
|  | `sumstats/block_NNN_genes.rds` (+ `.tsv`) | gene table: Σ summaries, lead variants, nominal min p |
| `permute` | `permute/block_NNN.rds` | null min-p distributions per gene |
|  | *updates the gene table* | adds permutation p-values |
| `unlock` (opt-in) | `unlock/block_NNN.rds` | lead variants refitted with Σ re-estimated per SNP |

Run any stage alone with `run_delta_block(block, outdir, stages = ...)`.
Re-running a stage with `overwrite = TRUE` deletes that block's downstream
outputs, which would otherwise be stale. Read any intermediate with
`delta_read(outdir, what, block)`.

## Tests

Three tests are reported for every variant, all from one joint GLS fit of the
K1 = K + 1 genotype coefficients:

| Test | Hypothesis | df |
|---|---|---|
| `dyn` (primary) | genotype × context slopes all zero, main effect free | K |
| `joint` | any genetic effect | K + 1 |
| `static` | main effect (at the centre of the context basis), slopes free | 1 |

### Gene table columns

* `status`, `message`: `ok`, `skipped_min_donors`, `lock_error`, `not_in_ann`,
  `no_genotype_fileset`, `no_cis_variants`, `cis_error`, `screen_error`, or
  `permutation_error`.
* `n_donors`, `alpha`, `conv`, `nll`: usable donors, overdispersion, and REML
  convergence/objective.
* `sigma_<coord>`: locked between-donor variance per coordinate.
* `pve_slope`, `pve_<coord>`: share of between-donor expression variance due to
  the slopes.
* `ratio_<coord>`: predicted test inflation of a random-intercept-only model,
  which is `1 + ratio`.
* `chr`, `window_start`, `window_end`, `n_snp`: the cis window.
* `lead_<test>`, `min_p_<test>`: lead variant and nominal min p.
* `n_perm`, `p_perm_emp_<test>`, `p_perm_beta_<test>`: permutation replicates,
  empirical p, and FastQTL-style beta-approximated p.
* `beta_a_<test>`, `beta_b_<test>`: fitted beta shape parameters, for per-gene
  nominal thresholds.
* `fdr_<test>`: BH across genes, added by `delta_collect()`.

### Per-variant columns

* `gene_id`, `variant_id`, `chr`, `pos`, `effect_allele`, `other_allele`,
  `af`, `n_donors`: identifiers; `af` is the effect-allele frequency in the
  usable donors.
* `beta_<coord>`, `se_<coord>`, `p_<coord>`: genotype effect on each
  coordinate (`intercept`, then the context columns).
* `p_joint`, `p_dyn`: the joint and dynamic tests.

The stored table is wide (one row per gene × variant). `delta_long()` converts
it to one row per gene × variant × coordinate and can attach `sigma_coord` and
the permutation p-values from the gene table.

### Contrasts between contexts

```r
f <- delta_snp_fit("Bcell_run", "ENSG00000164308", "rs2248374", robust = TRUE)
delta_contrast(f, "pt_1", "pt_2")      # gamma_1 - gamma_2 with its full covariance
```

The default Σ is diagonal, so it has no biological cross-coordinate covariance.
For contrast tests use `robust = TRUE` (sandwich covariance), or set up the run
with `delta_settings(sigma = "unstructured")`.

## Default settings

`delta_settings()` defaults reproduce the OneK1K B-cell scan:

* **Overdispersion.** Conditional: one α per gene from all cells, with the mean
  fixed at the per-donor fits, and no shrinkage.
* **Offset.** The log size factor enters with its coefficient fixed at 1.
* **Σ.** Diagonal.
* **Cis window.** Gene body ± 1 Mb.
* **Donors.** At least 50 usable donors per gene.
* **Permutation.** Adaptive: 1,000 replicates, extended to 10,000 when fewer
  than 10 null min-p values reach the observed dynamic-test min-p.

Per-gene permutation seeds are derived from the gene ID, so results do not
depend on block composition or the number of workers.

## Unlocked refit (opt-in)

The null lock estimates Σ under no genetic effect. For a causal variant the
genetic slope variance is absorbed into Σ, which makes the SE conservative.
`delta_settings(unlock = TRUE)` adds a stage that re-estimates Σ by REML
*jointly with* the genotype effects at the lead variants of candidate genes.
That is the SE a one-stage LMM gives. The unlocked statistics are stored but
**no gene-level p-value is derived from them**: calibrating a
selected-then-unlocked statistic is not settled.

## Validation status

* Against the original analysis scripts on identical inputs, including a full
  500-gene OneK1K block: Stage 1, Σ, the REML objective, nominal statistics,
  and permutation p-values agree exactly.
* Unlocked SE matches lme4 on Gaussian data (ratio 1.00), while the locked SE
  is conservative.
* `R CMD check` passes, and the test suite covers REML against a brute-force
  implementation, screen equivalence, permutation reproducibility, PLINK allele
  orientation, and stage resumption.
