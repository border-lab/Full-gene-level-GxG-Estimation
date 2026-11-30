# MC-REML: additive, dominance and within-gene GxG variance components

This folder holds five files that run MC-REML on UK Biobank genotypes. MC-REML is a Monte Carlo AI-REML in the style of BOLT-REML. One run fits one trait and writes one row of results: the variance components of additive (A), dominance (D) and within-gene additive-by-additive (GxG) effects, plus noise.


## 1. Overview

The model for a quantitative trait `y` on `n` samples is

```
y = X b + sum_c g_c + e          V = sum_c s2_c K_c + s2_e I
```

- `X` holds the covariates and the intercept. They are fixed effects.
- `c` runs over the requested genetic components: any non-empty subset of A, D and GxG. The noise variance `s2_e` is always fitted.
- The output is the REML estimate of every `s2_c` and of `s2_e`, the ratios `h2_c = s2_c / (sum_c s2_c + s2_e)`, and standard errors for all of them.

No n x n matrix is formed. Each kernel exists only as a product `B -> K B`, computed from packed genotypes held in memory.

The three kernels are below. `g` is the genotype (0, 1, 2), `p` is the allele frequency of the SNP in the fit samples, and `q = 1 - p`.

```
A     K_A   = Z Z' / m                                     z = (g - 2p) / sqrt(2pq)
D     K_D   = D D' / m                                     d = -p/q, 1, -q/p   for g = 0, 1, 2
GxG   K_GxG = 1/(N c) * sum_genes sum_{j<k} h_jk h_jk'     h_jk = z_j * z_k    (elementwise; z as in A)
```

- `m` is the number of polymorphic SNPs (`0 < p < 1`). A and D use the same `m`. Monomorphic SNPs are coded as zero and are not counted.
- The D code has mean 0 and variance 1 under Hardy-Weinberg proportions.
- `N` is the number of within-gene SNP pairs `j < k`, summed over genes. Monomorphic SNPs are removed from their genes, and genes left with fewer than 2 SNPs are dropped. A pair that lies in two genes is counted once for each gene.
- `c` is the normalising constant of the GxG kernel: `c = 1 + (1/N) * sum_genes sum_{a<b} R_ab s_a s_b`, with `R_ab = z_a' z_b / n` and `s_a = mean(z_a^3)`. The code stops if `c` is not positive.
- In the code and in the output, `N` is called `P` (column `gxg_P`) and `c` is called c-hat (column `gxg_c`).

Covariates are handled by projection, `M = I - X (X'X)^-1 X'`. See section 8.

## 2. How the five files fit together

```
head node                                  compute node
---------                                  ------------
bash MCREML_pipeline.sh
  |
  |-- srun mkdir -p <DIR>/logs  -------->  log directory created
  |
  +-- sbatch <CODE>/run_MCREML.sh ... -->  run_MCREML.sh              environment, threads
                                             |
                                             +-- python3 run_MCREML.py     one fit, data to result
                                                   |
                                                   |-- Function_input.py        inputs, kernel products
                                                   |-- Function_estimation.py   mc_reml, reml_se, h2_se
                                                   |
                                                   +-> <DIR>/<TRAIT>_<chr label>_<components>.tsv
```

| File | Runs on | Responsible for |
|---|---|---|
| `MCREML_pipeline.sh` | head node, with `bash` | Parameters and submission. Holds the parameters of the fit, the Slurm resources and the data and output paths. Creates the log directory through `srun`. Submits the job with `sbatch` and prints the job id, the log path and the result path. |
| `run_MCREML.sh` | compute node, as the Slurm job | Environment and threads. Activates the conda environment, sets BLAS to one thread, sets the numba thread count and cache directory, and puts fastg on `PYTHONPATH`. Passes all its arguments unchanged to `run_MCREML.py` and adds `--threads`. It has no `#SBATCH` lines; all resources come from the `sbatch` command in the pipeline. |
| `run_MCREML.py` | compute node | One fit, from reading the data to writing the result file. |
| `Function_input.py` | imported by `run_MCREML.py` | Input and kernels: sample IDs, phenotype, covariates, packed genotypes, gene tables, and the products `K_A B`, `K_D B`, `K_GxG B`. |
| `Function_estimation.py` | imported by `run_MCREML.py` | The REML optimiser and the standard errors. It knows nothing about genotypes. It only calls the kernel function it is given. |

### Why the code path is spelled two ways

On the cluster this was written for, the home directory is `/home/<user>` on the head node. The same directory is mounted read-only as `/cluster-home/<user>` on the compute nodes. Data and results live under `/dbgap/...`, which exists on the compute nodes only. The scripts reflect this in three places.

- `CODE` is `/home/<user>/...` in `MCREML_pipeline.sh`, because `sbatch` reads the job script on the head node at submit time. `CODE` is `/cluster-home/<user>/...` in `run_MCREML.sh`, because the job runs on a compute node.
- The log directory is under `/dbgap`, so the head node cannot create it. The pipeline creates it with a short `srun` job (1 CPU, 2 minutes, run from `/tmp`). The directory must exist before the job starts, or Slurm cannot open the job's output file.
- The code directory is read-only on the compute nodes, so numba cannot write its compilation cache next to the sources. `NUMBA_CACHE_DIR` points to a writable directory under `/dbgap`.

## 3. Requirements

- **Slurm**: `sbatch` and `srun`.
- **Python 3** in a conda environment. `run_MCREML.sh` activates an environment named `tfenv`. The code imports these packages: `numpy`, `pandas`, `scipy` (`scipy.sparse.linalg`, `scipy.optimize`), `numba`, `pgenlib` and `fastg`. Everything else is from the standard library (`argparse`, `os`, `time`, `concurrent.futures`). No versions are pinned in the code.
- **fastg**. Genotypes are held in memory as packed genotypes from the Python library `fastg` (Mailman-style products compiled with numba). `fastg` is a private, unpublished library of our lab. It is not part of this repository. This code also needs `fastg.CodedOperator`, a local addition that is not in the upstream library yet. Any fit that includes D uses it.
- **Genotypes as plink2 filesets** (`.pgen`, `.pvar`, `.psam`), one per chromosome. They are read with `pgenlib`. plink2 itself is not called by this code. All SNP filtering is done beforehand; the code applies no filter.

The parts of fastg that the code relies on:

| fastg object | Used for |
|---|---|
| `PackedGenotypes.empty(n, m, encoding='ternary')` and `.write(col, block)` | Building the packed matrix chunk by chunk. |
| `.n`, `.m`, `.shape`, `.base`, `.code_counts()` | Sizes, the encoding check, and genotype counts per SNP. |
| `.words` | Direct decoding of gene SNPs for the GxG kernel. The code assumes the ternary layout: a `uint64` array of shape `(ceil(m / 40), n)`, 40 SNPs per word, each byte holding 5 SNPs as a base-3 number. |
| `StandardizedOperator(P, scale="hwe")` with `.scale`, `.shape`, `@` and `.T` | The A kernel when A is the only one of A and D. |
| `CodedOperator(P, values)` with `.genotype_sums`, `.adjoint_from_sums` and `@` | The A and D kernels together. |

## 4. Input files

| Input | File | Location set by |
|---|---|---|
| Genotypes | `<GENO_DIR>/ukb_imp_chr<c>_v3.pgen`, `.pvar`, `.psam`, one set per chromosome `<c>` | `GENO_DIR`, `CHROMS` |
| Phenotype | `<PHEN_DIR>/<TRAIT>.phen` | `PHEN_DIR`, `TRAIT` |
| Covariates | `<cov_dir>/ukb4777.processed_and_post.plinkPCs.tab.gz` or `<cov_dir>/UKB_biochemistry.051619.cov` | default of `--cov_dir` in `run_MCREML.py` |
| Gene tables (GxG only) | `<GENE_DIR>/gene_table_chr<c>.tsv`, one per chromosome | `GENE_DIR`, `CHROMS` |

The file name patterns are written in `run_MCREML.py`.

### Genotypes

- `.psam`: tab-separated with a header line that contains `IID`. A leading `#` in the header is removed, so `#FID IID ...` and `#IID ...` both work. IIDs must be unique. Every chromosome must list the same samples in the same order; this is checked.
- `.pgen`: hard calls (0, 1, 2, missing). Dosages are not used. Every variant in the file is used.
- `.pvar`: read only for GxG, to check the gene tables. Optional `##` lines, then a tab-separated header line that contains `ID`.
- A missing call is replaced by the mean of that SNP over the fit samples, rounded to the nearest integer. Each SNP needs at least one observed call among the fit samples.
- Allele frequencies, and so the standardization, are computed on the fit samples after this fill.

### Phenotype

Tab-separated with a header. The code uses two columns: `IID`, and a column whose name equals the trait name (the same name as the file). Other columns are ignored. A sample with a missing value, or absent from the file, is not used. The phenotype is used as given; the code does not transform it.

### Covariates

The trait name selects the file:

| Trait name | Covariate file |
|---|---|
| starts with `biochemistry_` | `UKB_biochemistry.051619.cov` |
| anything else | `ukb4777.processed_and_post.plinkPCs.tab.gz` |

Both are tab-separated with a header. Required columns:

| Columns | Use |
|---|---|
| `FID`, `IID` | Sample IDs. Samples are matched by `IID`. |
| `cov_ASSESS_CENTER`, `cov_GENO_ARRAY`, `cov_SEX` | Categorical. One-hot coded, first level dropped. |
| `cov_AGE`, `cov_AGE_SQ`, `PC1` ... `PC20` | Quantitative. |
| `biochemistry_dilutionfactor` | Quantitative. Biochemistry traits only. |

The code stops if a non-biochemistry trait is given a covariate file that contains `biochemistry_dilutionfactor`.

The design matrix `X` is built as follows.

1. Rows with a missing quantitative covariate are removed.
2. Every column whose name contains `PC` is multiplied by the square root of the number of remaining rows.
3. An intercept column `const` is added.
4. On the fit samples, columns with standard deviation below 0.01 are dropped (never `const`).
5. On the fit samples, columns that are linear combinations of earlier columns are dropped (Gram-Schmidt, `const` first, relative tolerance 1e-8). The fit depends only on the column space of `X`, so this does not change it.
6. The code stops if `X` is still rank deficient.

### Gene tables

One table per chromosome, tab-separated with a header, in long format: one row per SNP of a gene. The code uses three columns and ignores any others.

| Column | Meaning |
|---|---|
| `gene_id` | Gene identifier. Rows with the same `gene_id` form one gene. |
| `snp_idx` | 0-based row of the SNP in that chromosome's `.pvar`. |
| `snp_id` | Variant ID at that row. |

The code checks that `snp_id` equals the `.pvar` ID at row `snp_idx` for every row and stops if not. So the gene tables must be built from the same `.pvar` files. Genes with fewer than 2 SNPs are dropped. The code that builds the gene tables is not in this folder.

### Samples of the fit

The fit uses every genotype sample that has a non-missing phenotype and a row in the covariate table. Samples keep the order of the `.psam`.

## 5. Running a fit

On the head node, in this folder:

```
bash MCREML_pipeline.sh
```

The script prints the run name, the inputs, the job id, the log path and the result path. Watch the job with `squeue -u $USER`. The log is under `/dbgap`, so it can be read from the compute nodes only.

All settings are variables at the top of `MCREML_pipeline.sh`. The values shown are the ones in the script, with site-specific names replaced by placeholders. Treat the paths as examples.

| Parameter | Value in the script | Meaning |
|---|---|---|
| `TRAIT` | `body_HEIGHTz` | Trait name: the phenotype file is `<PHEN_DIR>/<TRAIT>.phen`. |
| `CHROMS` | `"$(seq 1 22)"` | Chromosomes, as a space-separated list. |
| `COMPONENTS` | `"A D GxG"` | Subset of `A D GxG`, written in this order. Noise is always included. |
| `NMC` | `55` | Hutchinson probes in the fine phase. |
| `NMC_COARSE` | `15` | Hutchinson probes in the coarse phase. |
| `SEED` | `5` | Seed of the probes. |
| `GXG_RANK` | `9999` | Must stay 9999. See section 9. |
| `VERBOSE` | `--verbose` | Prints the REML trace and timings to the log. Set to `""` to drop them. |
| `PARTITION` | `<partition>` | Slurm partition of the job. |
| `CPUS` | `16` | CPUs of the job. Also the number of threads for the kernel products. |
| `MEM` | `120G` | Memory of the job. |
| `TIME` | `2-00:00:00` | Time limit of the job. |
| `NODE` | `<node>` | Pins the job to one node. `""` means any node. |
| `GENO_DIR` | `/dbgap/<project_dir>/<user>/Genotype/UKBimp_337K_HM3` | Directory of the genotype filesets (compute-node path). |
| `PHEN_DIR` | `/dbgap/<project_dir>/<user>/Phenotype/phen` | Directory of the phenotype files (compute-node path). |
| `GENE_DIR` | `/dbgap/<project_dir>/<user>/Genotype/UKBimp_337K_HM3/gxg_gene_table` | Directory of the gene tables (compute-node path). |
| `CODE` | `/home/<user>/Pipeline_Code_ADGXG_advance` | This folder, as the head node sees it. |
| `DIR` | `/dbgap/<project_dir>/<user>/results/MCREML_mailman` | Output directory and working directory of the job (compute-node path). |
| `LOG` | `$DIR/logs` | Directory of the Slurm log files. |

Two details about names:

- The chromosome label is `chr22` for one chromosome and `chr<first>-<last>` for several, for example `chr1-22`. It uses only the first and the last entry of `CHROMS`.
- `run_MCREML.py` always orders the components as A, D, GxG. If `COMPONENTS` is written in another order, the result path printed by the pipeline and the log file name will not match the result file that is written.

### What a new user must edit

| File | Edit |
|---|---|
| `MCREML_pipeline.sh` | `PARTITION`, `NODE`, `GENO_DIR`, `PHEN_DIR`, `GENE_DIR`, `CODE`, `DIR`. Also the partition list on the `srun` line that creates the log directory; it is written out there and does not use `PARTITION`. |
| `run_MCREML.sh` | The path of `conda.sh` and the environment name. The `PYTHONPATH` entry that points to the fastg source tree. `NUMBA_CACHE_DIR`, which must be writable from the compute nodes. `CODE`, which is this folder as the compute nodes see it. |
| `run_MCREML.py` | The default of `--cov_dir`. The pipeline does not pass this option, so the default is what a pipeline run uses. Also the two covariate file names, and the patterns `ukb_imp_chr<c>_v3` and `gene_table_chr<c>.tsv` if your files are named differently. |
| `Function_input.py` | The covariate column names in `build_covariate_table`, if your covariate file differs. |

`run_MCREML.sh` passes its arguments straight to `run_MCREML.py`. To use an option that the pipeline does not set, such as `--cov_dir`, add it to the `sbatch` call at the end of `MCREML_pipeline.sh`.

If your output directory is visible from the submit host, a plain `mkdir -p` can replace the `srun` line, and the two `CODE` variables can hold the same path.

## 6. Output

One tab-separated file with a header and one row:

```
<DIR>/<TRAIT>_<chr label>_<components>.tsv        e.g.  body_HEIGHTz_chr1-22_ADGxG.tsv
```

An existing file with the same name is overwritten. The Slurm log is `<DIR>/logs/reml_<TRAIT>_<chr label>_<components>_<jobid>.log`.

| Column | Meaning |
|---|---|
| `trait` | Trait name. |
| `chroms` | Chromosome label, e.g. `chr22` or `chr1-22`. |
| `components` | Fitted genetic components, e.g. `A`, `AD`, `ADGxG`. |
| `n` | Number of samples in the fit. |
| `m` | Number of SNPs read (all columns of the packed matrix). The kernels divide by the number of polymorphic SNPs, which is smaller if any SNP is monomorphic. |
| `n_covar` | Number of columns of `X` after the drops in section 4, including the intercept. |
| `s2a`, `s2d`, `s2gxg` | Variance component estimates, on the scale of the phenotype. Only the fitted components appear. |
| `se_s2a`, `se_s2d`, `se_s2gxg` | Their standard errors. |
| `s2e`, `se_s2e` | Noise variance and its standard error. |
| `h2a`, `h2d`, `h2gxg` | `s2_c / (sum of all components + s2e)`. |
| `se_h2a`, `se_h2d`, `se_h2gxg` | Their standard errors (delta method). |
| `gxg_n_genes` | Genes in the GxG kernel. GxG fits only. |
| `gxg_P` | Number of within-gene SNP pairs, `N` in section 1. GxG fits only. |
| `gxg_c` | Normalising constant `c` of the GxG kernel. GxG fits only. |
| `gxg_r` | The value of `--gxg_rank` (9999). GxG fits only. |
| `gxg_max_rank` | Always `full` in this version. GxG fits only. |
| `converged` | `True` if the convergence rule of section 8 was met. The row is written either way. |
| `n_iters` | Optimiser iterations used (at most 30). Rejected steps and the switch from the coarse to the fine phase each count as one. |
| `n_reject` | Number of rejected trial steps. |

Columns appear in this order: `trait` to `n_covar`; then `s2` and `se_s2` for each component and for noise; then `h2` and `se_h2` for each component; then the `gxg_` columns; then `converged`, `n_iters`, `n_reject`.

### Blank standard errors

A blank standard error means that the component is at its lower bound at the end of the fit. The bound is 0 for a genetic component and `1e-9 * var(y)` for noise. A component counts as at its bound if it is within `1e-8 * var(y)` of it. Standard errors from the information matrix are not valid on the boundary, so the code writes none (NaN, which appears as an empty field). The same holds for the `h2` of that component. The standard errors of the other components are then computed with the bound component held fixed.

A blank would also appear if the inverse information matrix had a negative diagonal entry. The code does not report this case separately.

## 7. Function reference

### `run_MCREML.py` (script)

Command-line arguments:

| Argument | Default | Meaning |
|---|---|---|
| `--trait` | required | Trait name. Selects the phenotype file and column, and the covariate file. |
| `--chroms` | `22` | One or more chromosome numbers. The SNP columns follow this order. |
| `--components` | `A` | One or more of `A`, `D`, `GxG`. Reordered to A, D, GxG. |
| `--geno_dir` | site-specific path | Directory of the genotype filesets. |
| `--phen_dir` | site-specific path | Directory of the phenotype files. |
| `--cov_dir` | site-specific path | Directory of the two covariate files. Not set by the pipeline. |
| `--gene_dir` | site-specific path | Directory of the gene tables. Read only for GxG. |
| `--out_dir` | site-specific path | Output directory. Created if missing. |
| `--gxg_rank` | `9999` | Rank of the GxG kernel. Only the exact kernel (9999) is available; a value below 9999 together with GxG is an error. |
| `--nmc` | `100` | Hutchinson probes in the fine phase. |
| `--nmc_coarse` | `15` | Hutchinson probes in the coarse phase. |
| `--seed` | `1` | Seed of the probes. |
| `--verbose` | off | Prints the REML iterations, elapsed times and kernel timings. |
| `--threads` | `1` | numba threads. `run_MCREML.sh` sets it to the CPUs of the job. |

The pipeline passes every argument except `--cov_dir` and `--threads`, so the defaults of the other options matter only when the script is called directly.

Steps, in order:

1. Parse the arguments and set the number of numba threads.
2. Order the components as A, D, GxG. Stop if GxG is requested with `--gxg_rank` below 9999.
3. Build the file names: genotype prefixes, phenotype file, covariate file.
4. Read the sample IDs from the first `.psam`, the phenotype and the covariates. Select the fit samples. This gives `rows`, `y` and `X`.
5. Read the genotypes of all chromosomes for these samples into one packed matrix `P`.
6. Build the kernel products. A without D uses `additive_kernel`. Any set with D uses `additive_dominance_kernels`, which computes `K_A B` and `K_D B` together; if A was not requested its product is computed and discarded. GxG reads the gene tables and uses `gxg_kernel`.
7. Wrap them in one function `K_all(B)` that returns the products in the order A, D, GxG. The number of calls and the time per kernel group are recorded, and printed at the end with `--verbose`.
8. Choose the starting point, as fractions of `var(y)`: A alone 0.15 and 0.85 for noise; A and D 0.15, 0.01 and 0.84; A, D and GxG 0.15, 0.01, 0.01 and 0.83. Any other set uses the default of `mc_reml`.
9. Run `mc_reml`, then `reml_se` and `h2_se`.
10. Write the one-row result file.

The script also defines three small helpers: `log_time(label)` prints the elapsed hours, `timed(group, fn, B)` applies a kernel and records its time, and `K_all(B)` is the kernel function passed to `mc_reml`.

### `Function_input.py`

| Function | Inputs | Returns | What it does |
|---|---|---|---|
| `read_psam_iids` | `pgen_prefix` | Array of IIDs in genotype row order. | Reads `<prefix>.psam`. Stops on duplicate IIDs. |
| `read_phenotype` | `phen_file`, `trait`, `iids` | Float array of length `len(iids)`, NaN where there is no value. | Reads the phenotype file and aligns column `trait` to `iids` by IID. Stops if no sample matches. |
| `build_covariate_table` | `cov_file`, `trait` | DataFrame indexed by IID, float64. | Builds the covariate columns of section 4 (steps 1 to 3) for all samples of the file. |
| `select_samples` | `iids`, `y_all`, `df_reg` | `(rows, y, X, x_cols)`: 0-based genotype rows of the fit samples, their phenotype, their covariate matrix, its column names. | Keeps samples with phenotype and covariates. Drops near-constant and linearly dependent covariate columns (section 4, steps 4 to 6). |
| `read_pvar_ids` | `pgen_prefix` | Array of variant IDs in `.pvar` order. | Reads the `ID` column of `<prefix>.pvar`, skipping `##` lines. |
| `read_gene_sets` | `gene_table_files`, `pgen_prefixes`, `snp_chrom_kept`, `snp_idx_kept`, `min_snps=2` | `(gene_ids, gene_sets)`; `gene_sets[g]` holds the columns of `P` that belong to gene `gene_ids[g]`. | Reads one gene table per chromosome, checks it against the `.pvar`, maps SNPs to columns of `P`, and keeps genes with at least `min_snps` SNPs. |
| `read_packed_chroms` | `pgen_prefixes`, `rows`, `iids`, `chunk=2000`, `encoding='ternary'` | `(P, snp_chrom, snp_idx)`: the packed genotypes (fit samples x all SNPs), and for each column its chromosome position in `pgen_prefixes` and its 0-based `.pvar` row. | Reads hard calls in chunks of `chunk` SNPs, fills missing calls with the rounded SNP mean, and writes each chunk into `P`. Checks every `.psam` against `iids`. |
| `additive_kernel` | `P`, `chunk_cols=16` | An (n, n) `LinearOperator` with attribute `m_used`. | `K_A B = Z (Z' B) / m` with `fastg.StandardizedOperator(P, scale="hwe")`. `m` is the number of SNPs with a positive scale. Wide `B` is processed `chunk_cols` columns at a time. |
| `code_values` | `P` | `(val_A, val_D, m_used)`; `val_A` and `val_D` have shape (m, 3). | Computes, for every SNP, the additive and the dominance code of genotypes 0, 1, 2 from the genotype counts. Monomorphic SNPs get zeros. |
| `additive_dominance_kernels` | `P`, `chunk_cols=16` | A function `B -> [K_A B, K_D B]` with attribute `m_used`. | Builds two `fastg.CodedOperator` objects from `code_values`. The pass that sums `B` over the carriers of genotype 1 and of genotype 2 is done once and shared by A and D. |
| `_unpack_values` | `words`, `cols`, `val`, `digit`, `out` | Nothing. Fills `out` of shape (len(cols), n). | numba. Looks up `val[c, g]` for the genotype `g` of every person at the SNPs `cols`, from the ternary packed words. |
| `unpack_columns` | `P`, `cols` | (n, len(cols)) `int8` array. | Unpacks the genotypes of the SNPs `cols` from `P`. |
| `_decode_tile` | `words`, `gcols`, `tabs`, `a`, `b`, `i0`, `L`, `Z` | Nothing. Fills `Z`. | numba. Decodes the standardized values of gene SNPs `a` to `b - 1` for the `L` people starting at `i0`. |
| `_gxg_apply` | `words`, `gcols`, `goff`, `tabs`, `B`, `out`, `Tloc`, `T`, `tile`, `hw`, `threads`, `maxg` | Nothing. Fills `out` of shape (n, k). | numba, parallel. Computes `H (H' B)`, where the columns of `H` are all within-gene pair products. Not yet divided by `N c`. Two sweeps over tiles of people: first `T = H' B`, then `out = H T`. |
| `gxg_kernel` | `P`, `gene_sets`, `c=None`, `tile=256`, `hw=96` | An (n, n) `LinearOperator` with attributes `P` (number of pairs), `n_genes` and `c`. | Prepares each gene (drops monomorphic SNPs, builds lookup tables, accumulates `c`) and returns the operator `B -> H (H' B) / (N c)`. `c` is computed unless given. Needs the ternary encoding. |

The module also defines the constant `_DIGIT`, a (243, 5) table that gives the genotype at each of the 5 positions of a packed byte.

### `Function_estimation.py`

| Function | Inputs | Returns | What it does |
|---|---|---|---|
| `make_projector` | `X` | An (n, n) `LinearOperator` `M`. | `M B = B - Q (Q' B)`, with `Q` an orthonormal basis of the columns of `X` (QR). |
| `_cg_batched` | `V`, `Bmat`, `x0=None`, `tol=1e-6`, `maxiter=1000` | `(X, ok)`. | Conjugate gradient for `V X = Bmat`, all columns advanced by one product per iteration. `ok` is `False` if a search direction has non-positive curvature or if `maxiter` is reached. |
| `reml_se` | `AI`, `Nmc`, `at_bound=None` | Array of standard errors, one per component including noise. NaN at a bound. | Standard errors from the inverse of `AI`, restricted to the components not at their bound, times `sqrt(1 + 1/Nmc)`. |
| `h2_se` | `s`, `AI`, `Nmc`, `at_bound=None` | `(h2, se_h2)`, one entry per genetic component. | `h2_c = s_c / sum(s)` and its standard error by the delta method. |
| `_trust_region_step` | `g`, `A`, `lo`, `Delta`, `jitter=1e-10` | `(p, gain, how)`: the step, its predicted gain, and the route taken (`newton`, `slsqp`, `fallback` or `cauchy`). | Maximises the quadratic model `g'p - 0.5 p'A p` subject to `p >= lo` and to the trust region. |
| `mc_reml` | `kernels`, `y`, `X`, and keyword options (below) | `(s, AI, info)`: the estimates (genetic components in order, then noise), the average information matrix at the last accepted point, and a dictionary with `converged`, `n_iters`, `n_reject`, `switch_it`, `at_bound`. | The MC AI-REML fit. `kernels` is one function `B -> [K_1 B, ..., K_K B]`, or a list of functions `B -> K_i B`. |

Keyword options of `mc_reml`:

| Option | Default | Meaning |
|---|---|---|
| `iters` | `30` | Maximum number of iterations. |
| `Nmc`, `Nmc_coarse` | `100`, `15` | Probes in the fine and in the coarse phase. |
| `cg_tol`, `cg_maxiter` | `1e-6`, `1000` | Relative residual and iteration limit of the CG solves. |
| `tol_ll`, `tol_ll_coarse` | `1e-4`, `1e-2` | Thresholds on the predicted gain: convergence, and the switch to the fine phase. |
| `eta1`, `eta2` | `1e-4`, `0.99` | Thresholds on the gain ratio: accept a step, expand the radius. |
| `alpha1`, `alpha2` | `0.25`, `3.5` | Factors that shrink and expand the radius. |
| `jitter` | `1e-10` | Relative ridge added to `AI` in the step problem. |
| `s_init` | `None` | Starting point as fractions of `var(y)`. Default: 0.1 split equally over the genetic components, 0.9 for noise. |
| `seed` | `None` | Seed of the probes. |
| `verbose` | `False` | Prints one line per iteration. |

`run_MCREML.py` sets only `Nmc`, `Nmc_coarse`, `s_init`, `seed` and `verbose`.

`mc_reml` has four inner functions:

| Inner function | What it does |
|---|---|
| `kall(B)` | Returns `[M K_1 M B, ..., M K_K M B]` from one call of the kernel function. |
| `vmat(s, B)` | Returns `V B = s_e M B + M (sum_c s_c K_c) M B`. |
| `eval_grad_ai(s)` | Solves the linear systems at `s` and returns the score, the average information, a success flag and the CG solutions. |
| `commit(sols)` | Stores CG solutions as the warm starts of later solves. Called for accepted points only. |

## 8. Method notes

**Covariates.** `M = I - X (X'X)^-1 X'`. The phenotype and the probes are projected once. Every kernel is applied as `M K M`, and the noise kernel is `M`. The fit therefore runs in the space orthogonal to `X`, and the traces estimated with projected probes are the restricted traces that REML needs. `var(y)` below means `y'My / (n - number of columns of X)`.

**Linear solves.** Every product with `V^-1` is a batched conjugate gradient solve. All right-hand sides advance together, and one CG iteration costs one application of all kernels to the block. The solve stops when every column has a relative residual below 1e-6, or fails after 1000 iterations. It also fails if `V` is found not to be positive definite. Solves are warm-started from the solutions at the last accepted point.

**Score and Hutchinson traces.** With `x = V^-1 y`, the score of component `c` is `0.5 * (x' K_c x - tr_c)`. The trace term `tr_c` is the average over the probes of `u' V^-1 K_c u`. The probes are `Nmc` vectors of +1 and -1, drawn once from `numpy.random.default_rng(seed)`, projected by `M`, and fixed for the whole fit. The products `K_c U` are computed once at the start and reused. `V^-1 y` and `V^-1 U` come from one CG solve on the block `[y, U]`.

**Average information.** `AI_cd = 0.5 * (K_c x)' V^-1 (K_d x)`, from a second CG solve with one right-hand side per component. It uses no probes.

**Two-phase probe schedule.** The fit starts with the first `Nmc_coarse` probes. When the predicted gain of a step falls below 1e-2, it switches to all `Nmc` probes and re-evaluates the score and `AI` at the current point. The coarse probes are the first columns of the same probe matrix. If `Nmc_coarse` is not smaller than `Nmc`, there is a single phase.

**Trust-region step with lower bounds.** Each iteration maximises the quadratic model `g'p - 0.5 p' AI p` over steps `p`, where `g` is the score. The constraints are the lower bounds, `s2_c >= 0` for genetic components and `s2_e >= 1e-9 * var(y)`, and the trust region `norm(diag(AI) * p) <= Delta`. There is no upper bound. `Delta` is infinite until a step is rejected. The step is found as follows.

1. The Newton step `AI^-1 g`, if it satisfies the constraints.
2. Otherwise SLSQP (`scipy.optimize.minimize`), started from the Newton step clipped to the bounds, then refined by an exact solve on the set of active bounds.
3. If SLSQP fails, the Newton step clipped to the bounds and shortened to the radius.
4. If that step predicts a loss, a projected gradient step.

The value of the model at the chosen step is the predicted gain, `dLL_pred`.

**Accepting a step.** The score and `AI` are evaluated at the trial point. The actual gain is approximated by the trapezoid rule, `0.5 * p' (g(s) + g(s + p))`. The step is accepted if the ratio of this gain to `dLL_pred` is above 1e-4. It is rejected outright if a CG solve fails at the trial point or if the norm of the score more than doubles. After a ratio below 1e-4, `Delta` becomes 0.25 times `norm(diag(AI) * p)`. After a ratio of 0.99 or more, `Delta` becomes the larger of its current value and 3.5 times that norm.

**Convergence rule.** The fit has converged when `dLL_pred` is below 1e-4 in the fine phase. There are at most 30 iterations. If the rule is not met, the last accepted point is still written, with `converged` set to `False`. If `V` is not positive definite at the starting point, the run stops with an error and writes nothing.

**Standard errors of the variance components.**

```
SE(s2) = sqrt(diag(AI_free^-1)) * sqrt(1 + 1/Nmc)
```

`AI_free` is `AI` at the final point, restricted to the components that are not at their bound. `Nmc` is the number of probes of the fine phase. The second factor is the allowance the code makes for the Monte Carlo noise of the trace estimates.

**Standard errors of h2.** `h2_c = s2_c / T`, where `T` is the sum of all components including noise. The standard error is `sqrt(grad' C grad)`. The gradient with respect to component `j` is `-s2_c / T^2`, plus `1/T` when `j = c`. `C` is `AI_free^-1 * (1 + 1/Nmc)`, with zeros in the rows and columns of components at their bound.

## 9. Practical notes

**Cost.** Measured on the full data: about 336K samples, 1.17M HapMap3 SNPs, 20,332 genes, 642,642 within-gene SNP pairs and 55 probes. An A + D + GxG fit took about 11 hours and about 82-87 GiB of memory on one node with 16-32 CPUs. Take this as an indication only.

**Threads.** The kernel products run on numba threads. `CPUS` in the pipeline becomes `--cpus-per-task`. `run_MCREML.sh` copies it into `NUMBA_NUM_THREADS`, which is the upper limit, and into `--threads`, which `run_MCREML.py` passes to `numba.set_num_threads`.

BLAS is kept at one thread: `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `OPENBLAS_NUM_THREADS` are set to 1. The parallel work is done by numba. In the GxG product each numba thread calls BLAS itself, on small buffers that fit in the CPU cache. A multithreaded BLAS would start further threads inside each of them and oversubscribe the CPUs. The remaining BLAS calls (covariate projection, small dense solves) are small next to the kernel products.

**Memory.** The packed genotype matrix dominates.

- The ternary packing stores 5 genotypes per byte, so `P` takes about `n * m / 5` bytes. For 336K samples and 1.17M SNPs this is roughly 73 GiB. This number is arithmetic from the layout, not a measurement.
- The probes, the stored products `K_c U` and the CG work arrays are float64 blocks of `n x Nmc` or `n x (Nmc + 1)`.
- Every GxG product allocates two work arrays of `threads x N x k` and `N x k` float64 values, where `N` is the number of pairs and `k` the number of columns of the block (up to `Nmc + 1`). Memory therefore grows with the number of threads. With 642,642 pairs and `k = 56` the first array is about 4.3 GiB at 16 threads and 8.6 GiB at 32.
- While reading, the code holds a few `int8` buffers of `chunk` (2000) SNPs by `n` samples.

**Precision.** Everything is float64: the probes, the kernel products, the CG solves and the covariates. There is no single-precision option. `int8` appears only in the read buffers and when gene SNPs are unpacked during GxG set-up.

**No rank truncation of the GxG kernel.** The GxG kernel is always exact. `--gxg_rank` must stay 9999; a smaller value together with GxG stops the run with an error. The columns `gxg_r` and `gxg_max_rank` are kept in the output. They hold the value of `--gxg_rank` and the word `full`.

**Other behaviour to know.**

- The code applies no SNP filter and no sample filter beyond the rule in section 4. Do the quality control and the MAF filter before, with plink2.
- A fit with D but without A still computes the A product and discards it.
- The two tuning arguments of `gxg_kernel`, `tile` (people per tile, 256) and `hw` (pair products per buffer, 96), are sized for the CPU cache.
- With `--verbose` the log shows the elapsed time after each stage, the GxG summary (genes, pairs, `c`), the location of the fastg copy in use, one line per REML iteration, and a table of calls and time per kernel group.

## License, citation, contact

TODO: add the license, the citation and the contact. (The code comments name Loh et al. 2015 for the optimiser and Zhu et al. 2015 for the dominance code; add the full references here.)
