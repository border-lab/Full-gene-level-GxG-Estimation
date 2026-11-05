# MC AI-REML on real UKB phenotypes: additive (A), dominance (D), within-gene epistasis (GxG)

Fits the variance components of one real phenotype,

    y = X b + g + e,   V = s2a K_A + s2d K_D + s2gxg K_GxG + s2e I,

with Monte-Carlo average-information REML (the BOLT-REML optimizer, Loh et al. 2015) and the covariates as fixed effects. Every kernel product is computed on the fly from the int8 genotype matrix (standardized in blocks, multithreaded); no `n x n` matrix is ever formed. Any subset of A, D, GxG can be fitted; E is always included.

Entry point: edit the parameter block of `MCREML_pipeline.sh` and run `bash MCREML_pipeline.sh` on the head node. It submits one Slurm job (`run_MCREML.sh` -> `run_MCREML.py`) and writes a one-row TSV `$DIR/<TRAIT>_<chr>_<components>.tsv`.

## MCREML_pipeline.sh

Head-node launcher: sets the parameters, creates the log directory on a compute node, submits `run_MCREML.sh` with `sbatch`, and prints where to find the log and the result.

- **Parameters (top of the script):** `TRAIT` (name of `$PHEN_DIR/<TRAIT>.phen`), `CHROMS` (`"22"` or `"$(seq 1 22)"`), `COMPONENTS` (subset of `A D GxG`, in this order), `NMC` / `NMC_COARSE` (Hutchinson probes, fine / coarse phase), `SEED`, `GXG_RANK` (rank of the GxG kernel; 9999 = exact), `VERBOSE`
- **Resources:** `PARTITION`, `CPUS` (also the number of threads for the kernel products), `MEM`, `TIME`, `NODE` (pin a node, `""` = any). int8 G is `n x m` bytes: 100K samples, chr22 ~1.7 GB, chr1-22 ~117 GB (whole genome: `MEM=180G`, `CPUS=32`)
- **Data (compute-node paths):** `GENO_DIR` with `ukb_imp_chr{c}_v3.{pgen,pvar,psam}` (its samples are the samples of the fit), `PHEN_DIR` with `<TRAIT>.phen`, `GENE_DIR` with `gene_table_chr{c}.tsv` (GxG gene sets, from `Scripts/Get_Gene_table.ipynb`)
- **Paths:** `CODE` is the head-node copy of this folder (sbatch reads `run_MCREML.sh` there); `DIR=.../results/MCREML_real/$(basename $GENO_DIR)` holds the results and `logs/` on the compute nodes
- **Run name:** `<TRAIT>_<chr label>_<components>`, e.g. `body_BMIz_chr22_ADGxG`; chr label is `chr22` or `chr1-22`, components are concatenated (`A`, `AD`, `ADGxG`) and match the name `run_MCREML.py` writes
- **Output:** `$DIR/<run>.tsv`; log `$DIR/logs/reml_<run>_<jobid>.log` (compute nodes only)

## run_MCREML.sh

Slurm job script. Activates the `tfenv` conda environment, sets BLAS to 1 thread (the kernel products are parallelized by their own threads, so BLAS must not oversubscribe the cores), `cd`s into `CODE` so Python finds `Function_input` / `Function_estimation`, and runs `run_MCREML.py --threads $SLURM_CPUS_PER_TASK` with all other arguments passed through unchanged.

- **Direct use:** `sbatch run_MCREML.sh --trait body_BMIz --chroms 22 --components A D GxG --gene_dir <dir> --verbose`

## run_MCREML.py

The fit for one trait. Reads the samples, phenotype and covariates, loads the int8 genotype of the requested chromosomes, builds the kernels, runs `mc_reml`, and writes the one-row TSV.

- **Arguments:** `--trait` (required), `--chroms` (default 22), `--components` (subset of `A D GxG`, default `A`; always stored in the order A, D, GxG), `--geno_dir`, `--phen_dir`, `--cov_dir`, `--gene_dir`, `--out_dir`, `--gxg_rank` (default 9999 = exact), `--nmc` (100), `--nmc_coarse` (15), `--seed` (1), `--verbose`, `--threads` (1)
- **Covariate file:** `UKB_biochemistry.051619.cov` for traits named `biochemistry_*`, otherwise `ukb4777.processed_and_post.plinkPCs.tab.gz` (both in `--cov_dir`)
- **Samples:** all pgen samples with both the phenotype and the covariates, in pgen order. MAF > 1% is applied upstream (plink2), so there is no MAF filter here; missing calls are set to the rounded SNP mean
- **Kernels:** A and D share one pass over G (`genetic_kernels`); GxG is the within-gene AxA operator (`gxg_kernel`) built from the gene tables of the same chromosomes, matched to the columns of G
- **Output row** (`<out_dir>/<trait>_<chr>_<components>.tsv`): `trait chroms components n m n_covar`; per component `c` in {a, d, gxg}: `s2c se_s2c`, then `s2e se_s2e`, then `h2c se_h2c` (h2c = s2c / sum of all components, delta-method SE); with GxG: `gxg_n_genes gxg_P gxg_c gxg_r gxg_max_rank`; then `nmc converged n_iters n_reject at_bound`. A component estimated at its bound (0) has SE `NaN`

## Function_input.py

Data loading and the kernel operators.

- **`read_psam_iids`, `read_phenotype`:** IIDs in pgen order; phenotype reindexed to them (NaN where missing)
- **`build_covariate_table`:** rebuilds the covariates of `get_phen.ipynb` from the raw file: age, age^2, PC1-20 (scaled by sqrt(N)), one-hot assessment center / genotyping array / sex (first level dropped), intercept; `biochemistry_dilutionfactor` for biochemistry traits
- **`select_samples`:** fit samples = pgen samples with phenotype and covariates; drops nearly constant covariate columns (sd < 0.01) and linearly dependent ones (Gram-Schmidt); returns `rows, y, X, x_cols`
- **`read_genotype_chroms`:** hard calls of one or more chromosomes side by side as `(n, m)` int8 (0/1/2, -9 missing), plus `snp_chrom` / `snp_idx` (position of each column's chromosome and its 0-based `.pvar` row). Every `.psam` must list the same samples in the same order
- **`fill_missing_rounded_mean`:** in place, -9 -> rounded SNP mean (keeps G int8)
- **`read_gene_sets`:** gene sets as column indices of G from the long-format gene tables (`gene_id snp_idx snp_id ...`); checks `snp_id` against the `.pvar`, drops SNPs that are not columns of G and genes left with < 2 SNPs
- **`genetic_kernels(G, ('A','D'), n_threads)`:** `K_A = Z Z'/m` (HWE standardization) and `K_D = D D'/m` (GCTA dominance code) as `LinearOperator`s sharing ONE pass over G per apply; monomorphic SNPs get weight 0; each thread owns one `(n, 512)` float32 block buffer
- **`gxg_kernel(G, gene_sets, r, n_threads)`:** within-gene additive-by-additive kernel `W = 1/(2Pc) sum_g [Kt_g o K_g - Dt_g Dt_g']`, `K_g = Z_g Z_g'`, `Zt_g` = rank-`r` truncation of `Z_g`; equals `(1/(Pc)) sum_g sum_{j<k} h_jk h_jk'` with `h_jk = z_j o z_k` at full rank and is PSD for every `r`. `P = sum_g m_g(m_g-1)/2`; `c` = third-moment plug-in for the mean Var(z_a z_b), so that tr(W) is about n. Nothing n-sized is stored: `Z_g` is rebuilt from G on every apply and packed into `(512, n)` float32 buffers per thread. Attributes `W.P, W.n_genes, W.rank, W.c`

## Function_estimation.py

Matrix-free MC AI-REML. Kernels enter as ONE function `B -> [K_1 B, ..., K_K B]`, so all kernels come from one pass over the genotypes.

- **Covariates by projection:** `M = I - X(X'X)^-1 X'`; y and the probes are projected, every kernel is applied as `M K_i M`, the noise kernel is `M`. Exact REML with X as fixed effects
- **`mc_reml(kernels, y, X, Nmc=100, Nmc_coarse=15, seed, verbose)`:** BOLT-REML optimizer: Hutchinson traces with `Nmc` fixed Rademacher probes (drawn once; the coarse phase uses the first `Nmc_coarse`), each iteration a small QP (AI quadratic model over the box `s_i >= 0, s_e >= 1e-9 var(y)`) inside an adaptive trust region, trapezoid-rule gain for accept / reject. `V^-1 y` and the probe solves share one batched, warm-started CG. Returns `s` (components, then e), `AI` at the full `Nmc`, and `info` (`converged, n_iters, n_reject, switch_it, at_bound`)
- **`reml_se(AI, Nmc, at_bound)`:** `sqrt(diag(AI_free^-1)) * sqrt(1 + 1/Nmc)`; components at their bound get NaN
- **`h2_se(s, AI, Nmc, at_bound)`:** `h2_i = s_i / sum(s)` and its delta-method SE, bound components held fixed

## combine_UKB.sh

Legacy job script from the simulation code (`Simulation_Code/MCREML_real`), kept for reference. Its positional interface (`N M PGEN GENE_TABLE PHEN_DIR TRAIT ITERS NMC R`) and the flags it passes (`--n --m --pgen --gene_table --iters --r`) are **not** accepted by the current `run_MCREML.py`; use `MCREML_pipeline.sh` instead.
