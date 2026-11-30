from Function_input import *
from Function_estimation import mc_reml, reml_se, h2_se
import argparse
import os
import time
import numba

parser = argparse.ArgumentParser()
parser.add_argument('--trait', type=str, required=True)
# Chromosomes, e.g. --chroms 22  or  --chroms $(seq 1 22)
parser.add_argument('--chroms', type=int, nargs='+', default=[22])
# Genetic components to estimate (E is always included), e.g. --components A D
parser.add_argument('--components', type=str, nargs='+', default=['A'],
                    choices=['A', 'D', 'GxG'])

# Paths
parser.add_argument('--geno_dir', type=str,
                    default='/dbgap/martinzh_ukb16549/ziyanzha/Genotype/UKBimp_100K_HM3')
parser.add_argument('--phen_dir', type=str,
                    default='/dbgap/martinzh_ukb16549/ziyanzha/Phenotype/phen')
parser.add_argument('--cov_dir', type=str,
                    default='/dbgap/martinzh_ukb16549/martin/UKBB_trait_from_Steven')
parser.add_argument('--gene_dir', type=str,                 # long-format gene tables, one per chromosome (GxG)
                    default='/dbgap/martinzh_ukb16549/ziyanzha/Genotype/UKBimp_337K_HM3/gxg_gene_table')
parser.add_argument('--out_dir', type=str,
                    default='/dbgap/martinzh_ukb16549/ziyanzha/results/MCREML_real')
# GxG kernel
parser.add_argument('--gxg_rank', type=int, default=9999)     # rank r of the GxG kernel; 9999 = exact
# MC-REML
parser.add_argument('--nmc', type=int, default=100)          # Hutchinson probes (fine phase)
parser.add_argument('--nmc_coarse', type=int, default=15)    # probes in the coarse phase
parser.add_argument('--seed', type=int, default=1)
parser.add_argument('--verbose', action='store_true')        # print the REML iterations
parser.add_argument('--threads', type=int, default=1)        # numba threads for packing and the kernel products
args = parser.parse_args()
numba.set_num_threads(args.threads)

t_start = time.time()


def log_time(label):
    """Elapsed hours since the start, printed only with --verbose."""
    if args.verbose:
        print('[time] %s: %.2f h' % (label, (time.time() - t_start) / 3600), flush=True)


trait = args.trait
components = [c for c in ('A', 'D', 'GxG') if c in args.components]   # fixed order: A, D, GxG

if 'GxG' in components and args.gxg_rank < 9999:
    parser.error('rank truncation is not available on packed genotypes; use --gxg_rank 9999')


pgen_prefixes = ['%s/ukb_imp_chr%d_v3' % (args.geno_dir, c) for c in args.chroms]
phen_file = '%s/%s.phen' % (args.phen_dir, trait)
if trait.startswith('biochemistry_'):
    cov_file = args.cov_dir + '/UKB_biochemistry.051619.cov'
else:
    cov_file = args.cov_dir + '/ukb4777.processed_and_post.plinkPCs.tab.gz'

# ---------------- samples, phenotype, covariates ----------------
iids = read_psam_iids(pgen_prefixes[0])
y_all = read_phenotype(phen_file, trait, iids)
df_reg = build_covariate_table(cov_file, trait)
rows, y, X, x_cols = select_samples(iids, y_all, df_reg)

# ---------------- genotype: packed (fastg), standardized on the fly ----------------
# MAF > 1% is applied upstream (plink2), so no MAF filter here.
# Read in chunks, missing calls -> rounded SNP mean, written straight into P.
P, snp_chrom, snp_idx = read_packed_chroms(pgen_prefixes, rows, iids)
log_time('genotype read + fill + pack')

# ---------------- kernels ----------------
comps_AD = [c for c in components if c != 'GxG']
kern_AD = None                                             # no A or D requested
if comps_AD == ['A']:                                      # A alone: Z Z' / m, HWE standardization
    K_A = additive_kernel(P)
    kern_AD = lambda B: [K_A @ B]
elif comps_AD:                                                          # with D: A and D from one shared pass over P
    K_both = additive_dominance_kernels(P)
    pick = [('A', 'D').index(c) for c in comps_AD]

    def kern_AD(B):
        out = K_both(B)                                    # [K_A B, K_D B]
        return [out[i] for i in pick]

# Within-gene AxA; the gene SNPs are decoded from P on every product (gene sets index the columns of P)
K_gxg = None

if 'GxG' in components:
    gene_files = ['%s/gene_table_chr%d.tsv' % (args.gene_dir, c) for c in args.chroms]
    gene_ids, gene_sets = read_gene_sets(gene_files, pgen_prefixes, snp_chrom, snp_idx)
    K_gxg = gxg_kernel(P, gene_sets)
    if args.verbose:
        print('GxG: %d genes, P = %d, c-hat = %.6f' % (K_gxg.n_genes, K_gxg.P, K_gxg.c), flush=True)

                                            
if args.verbose:                                           # which copy of the library is in use
    print('fastg: %s' % os.path.dirname(fastg.__file__), flush=True)
log_time('kernels built')

kstat = {}                                                 # (kernel group, columns) -> [calls, seconds]


def timed(group, fn, B):
    """Apply fn to B and add the call to kstat."""
    t0 = time.time()
    out = fn(B)
    rec = kstat.setdefault((group, B.shape[1] if B.ndim == 2 else 1), [0, 0.0])
    rec[0] += 1
    rec[1] += time.time() - t0
    return out


def K_all(B):
    """[K_A B, K_D B, K_GxG B] for the requested components, in that order."""
    out = timed(''.join(comps_AD), kern_AD, B) if kern_AD is not None else []
    if K_gxg is not None:
        out = out + [timed('GxG', lambda X: K_gxg @ X, B)]
    return out

# ---------------- MC-REML: V = sum_c s2c K_c + s2e I, covariates X as fixed effects ----------------
# Starting point per component set, as fractions of var(y): components in order, then e
S_INIT = {'A':     [0.15, 0.85],
          'AD':    [0.15, 0.01, 0.84],
          'ADGxG': [0.15, 0.01, 0.01, 0.83]}
s_init = S_INIT.get(''.join(components))       # other sets -> None -> mc_reml default
s, AI, info = mc_reml(K_all, y, X, Nmc=args.nmc, Nmc_coarse=args.nmc_coarse,
                      s_init=s_init, seed=args.seed, verbose=args.verbose)
se = reml_se(AI, args.nmc, info['at_bound'])
h2, se_h2 = h2_se(s, AI, args.nmc, info['at_bound'])
log_time('REML done')
if args.verbose:                                           # kernel products by kernel group and width
    print('%-6s %5s %6s %7s %8s' % ('kernel', 'cols', 'calls', 'hours', 's/call'))
    for (group, k), (calls, sec) in sorted(kstat.items()):
        print('%-6s %5d %6d %7.2f %8.1f' % (group, k, calls, sec / 3600, sec / calls), flush=True)

# ---------------- output ----------------
chrom_label = ('chr%d' % args.chroms[0] if len(args.chroms) == 1
               else 'chr%d-%d' % (args.chroms[0], args.chroms[-1]))
os.makedirs(args.out_dir, exist_ok=True)
comp_label = ''.join(components)                           # e.g. A, AD, ADGxG
out_path = '%s/%s_%s_%s.tsv' % (args.out_dir, trait, chrom_label, comp_label)
row = {'trait': trait, 'chroms': chrom_label, 'components': comp_label,
       'n': len(y), 'm': P.m, 'n_covar': X.shape[1]}
for i, c in enumerate(components):                         # s order: components, then e
    row['s2' + c.lower()] = s[i]
    row['se_s2' + c.lower()] = se[i]
row['s2e'] = s[-1]
row['se_s2e'] = se[-1]
for i, c in enumerate(components):
    row['h2' + c.lower()] = h2[i]
    row['se_h2' + c.lower()] = se_h2[i]
if K_gxg is not None:
    rank = getattr(K_gxg, 'rank', None)                    # None for the exact version
    row.update({'gxg_n_genes': K_gxg.n_genes, 'gxg_P': K_gxg.P, 'gxg_c': K_gxg.c,
                'gxg_r': args.gxg_rank,
                'gxg_max_rank': int(rank.max()) if rank is not None else 'full'})
row.update({'converged': info['converged'], 'n_iters': info['n_iters'], 'n_reject': info['n_reject']})
pd.DataFrame([row]).to_csv(out_path, sep='\t', index=False)
