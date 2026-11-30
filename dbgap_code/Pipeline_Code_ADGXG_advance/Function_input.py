import numpy as np
import pandas as pd
import fastg
import pgenlib
from scipy.sparse.linalg import svds
from concurrent.futures import ThreadPoolExecutor
import scipy.sparse.linalg as spla
import numba
from numba import njit, prange


def read_psam_iids(pgen_prefix):
    """IIDs in pgen row order, from <pgen_prefix>.psam.

    The .psam header starts with '#' ('#FID IID ...' or '#IID ...'); the '#' is
    stripped so the IID column is found either way.  Raises if an IID appears
    twice, since every other input is matched to the genotype by IID.
    """
    psam = pd.read_csv(pgen_prefix + '.psam', sep='\t')
    psam.columns = [c.lstrip('#') for c in psam.columns]
    iids = psam['IID'].to_numpy()
    if len(set(iids)) != len(iids):
        raise ValueError('duplicate IIDs in %s.psam' % pgen_prefix)
    return iids


def read_phenotype(phen_file, trait, iids):
    """Phenotype aligned to iids (pgen order): a float array of len(iids),
    NaN where the person has no value (missing, or absent from the file).

    phen_file is tab-separated with columns FID, IID, <trait> (Phenotype/phen/<trait>.phen).
    """
    phen = pd.read_csv(phen_file, sep='\t')
    y_all = phen.set_index('IID')[trait].reindex(iids).to_numpy(dtype=float)
    if np.isnan(y_all).all():
        raise ValueError('no sample of %s matches the genotype IIDs' % phen_file)
    return y_all


def build_covariate_table(cov_file, trait):
    """Covariate table for all samples of cov_file, rebuilt from the raw file with
    the rules of get_phen.ipynb (verified against Phenotype/resid_phen).

    Rows: samples (index = IID).  Columns: age, age^2, PC1-20, one-hot assessment
    center / genotyping array / sex (first level dropped), intercept 'const';
    biochemistry traits (name starts with 'biochemistry_') also get
    biochemistry_dilutionfactor.  Samples with a missing quantitative covariate
    are dropped.  Nearly constant columns are removed later, on the fit samples
    (select_samples).
    """
    cov_list = ['cov_ASSESS_CENTER', 'cov_GENO_ARRAY', 'cov_SEX']
    qcov_list = ['cov_AGE', 'cov_AGE_SQ'] + ['PC%d' % x for x in np.arange(1, 21)]
    if trait.startswith('biochemistry_'):
        qcov_list = qcov_list + ['biochemistry_dilutionfactor']

    df_cov = pd.read_csv(cov_file, sep='\t')
    if not trait.startswith('biochemistry_') and 'biochemistry_dilutionfactor' in df_cov.columns:
        raise ValueError('%s is a main trait but %s is the biochemistry covariate file'
                         % (trait, cov_file))

    temp_df_cov = df_cov[['FID', 'IID'] + cov_list].copy()
    temp_df_cov.index = temp_df_cov['IID']
    temp_df_cov = pd.get_dummies(temp_df_cov[cov_list], columns=cov_list, drop_first=True)

    df_reg = df_cov[['FID', 'IID'] + qcov_list].copy()
    df_reg.dropna(inplace=True)
    df_reg.index = df_reg['IID']
    df_reg = df_reg.join(temp_df_cov)
    PC_list = [x for x in df_reg.columns if 'PC' in x]
    df_reg[PC_list] *= np.sqrt(df_reg.shape[0])
    df_reg['const'] = 1
    df_reg.drop(['FID', 'IID'], axis=1, inplace=True)
    return df_reg.astype(dtype=np.float64)


def select_samples(iids, y_all, df_reg):
    """Samples of the fit and their y and X, in pgen order.

    Samples: all pgen samples with both the phenotype and the covariates.

    Returns (rows, y, X, x_cols):
      rows   0-based pgen rows, strictly increasing (as pgenlib requires)
      y      phenotype of these samples (float64)
      X      covariates of these samples (float64): nearly constant columns
             (sd < 0.01, except 'const') dropped as in get_phen.ipynb, then
             columns that are linear combinations of others dropped (e.g. the
             dummies of a factor whose reference level has nobody in the fit
             samples sum to 'const').  The fit only uses the column space of X,
             so dropping them does not change it.
      x_cols names of the columns of X
    """
    rows = np.flatnonzero(~np.isnan(y_all) & pd.Index(iids).isin(df_reg.index))
    y = y_all[rows]

    temp_df_reg = df_reg.loc[iids[rows]]
    drop_list = [x for x in temp_df_reg if (temp_df_reg[x].std() < 1e-2) & (x != 'const')]
    temp_df_reg = temp_df_reg.drop(columns=drop_list)

    # Drop linearly dependent columns: Gram-Schmidt over 'const' first, then the
    # other columns in table order; a column is kept only if it adds a new direction.
    order = ['const'] + [c for c in temp_df_reg.columns if c != 'const']
    Q = np.empty((len(rows), 0))
    keep = set()
    for c in order:
        v = temp_df_reg[c].to_numpy(dtype=np.float64)
        r = v - Q @ (Q.T @ v)
        r = r - Q @ (Q.T @ r)                        # second pass: keeps Q orthonormal
        if np.linalg.norm(r) > 1e-8 * np.linalg.norm(v):
            Q = np.column_stack([Q, r / np.linalg.norm(r)])
            keep.add(c)
    temp_df_reg = temp_df_reg[[c for c in temp_df_reg.columns if c in keep]]

    X = temp_df_reg.to_numpy(dtype=np.float64)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError('covariate matrix X is rank deficient in the fit samples')
    return rows, y, X, list(temp_df_reg.columns)


def read_pvar_ids(pgen_prefix):
    """Variant IDs in .pvar row order (skips '##' meta lines)."""
    with open(pgen_prefix + '.pvar') as f:
        n_meta = 0
        for line in f:
            if not line.startswith('##'):
                break
            n_meta += 1
    pvar = pd.read_csv(pgen_prefix + '.pvar', sep='\t', skiprows=n_meta, usecols=['ID'])
    return pvar['ID'].to_numpy()


def read_gene_sets(gene_table_files, pgen_prefixes, snp_chrom_kept, snp_idx_kept, min_snps=2):
    """Gene sets for the within-gene AxA kernel, as column indices of G.  ('GxG')

    gene_table_files: one long-format gene table per chromosome, in the same
    order as pgen_prefixes (columns gene_id, snp_idx, snp_id, ...; snp_idx =
    0-based .pvar row, snp_id = ID at that row).
    snp_chrom_kept / snp_idx_kept: chromosome position and .pvar row of each
    column of G, i.e. snp_chrom and snp_idx from read_genotype_chroms on the
    same read as G.

    Gene-table SNPs that are not columns of G are dropped from their genes;
    genes left with fewer than min_snps SNPs are dropped (no within-gene pair).

    Returns (gene_ids, gene_sets): gene_sets[g] = G columns of gene gene_ids[g].
    """
    gene_ids, gene_sets = [], []
    for k, (gt_file, prefix) in enumerate(zip(gene_table_files, pgen_prefixes)):
        gt = pd.read_csv(gt_file, sep='\t')

        pvar_ids = read_pvar_ids(prefix)
        if not np.array_equal(pvar_ids[gt['snp_idx'].to_numpy()], gt['snp_id'].to_numpy()):
            raise ValueError('%s does not match %s.pvar' % (gt_file, prefix))

        col_of = np.full(len(pvar_ids), -1, dtype=np.int64)
        on_k = np.flatnonzero(snp_chrom_kept == k)
        col_of[snp_idx_kept[on_k]] = on_k

        gt['col'] = col_of[gt['snp_idx'].to_numpy()]
        gt = gt[gt['col'] >= 0]
        for gene_id, df_g in gt.groupby('gene_id', sort=False):
            if len(df_g) >= min_snps:
                gene_ids.append(gene_id)
                gene_sets.append(df_g['col'].to_numpy())
    return gene_ids, gene_sets






######new framework

def read_packed_chroms(pgen_prefixes, rows, iids, chunk=2000, encoding='ternary'):
    """Hard calls of one or more chromosomes, packed for fastg, without ever holding the int8 matrix.

    Replaces read_genotype_chroms + fill_missing_rounded_mean: each chromosome is read in
    chunks of `chunk` SNPs; in every chunk a missing call (-9) becomes the rounded mean of
    its SNP (the same rule as fill_missing_rounded_mean), then the chunk is written into P.
    Peak memory is P plus two chunks of len(rows) x chunk int8.

    pgen_prefixes: one prefix per chromosome, in the column order wanted.
    Every .psam must list exactly iids (same samples, same order).

    Returns (P, snp_chrom, snp_idx):
      P          fastg.PackedGenotypes, len(rows) x total m; row i = pgen row rows[i]
      snp_chrom  for each column, the position of its chromosome in pgen_prefixes
      snp_idx    for each column, its 0-based row in that chromosome's .pvar
    """
    m_list = []
    for prefix in pgen_prefixes:
        if not np.array_equal(read_psam_iids(prefix), iids):
            raise ValueError('%s.psam does not match iids' % prefix)
        reader = pgenlib.PgenReader((prefix + '.pgen').encode())
        m_list.append(reader.get_variant_ct())
        reader.close()

    n = len(rows)
    P = fastg.PackedGenotypes.empty(n, sum(m_list), encoding=encoding)
    buf = np.empty((chunk, n), dtype=np.int8)               # variant-major, as pgenlib fills it
    col = 0                                                 # next column of P
    for prefix, m in zip(pgen_prefixes, m_list):
        reader = pgenlib.PgenReader((prefix + '.pgen').encode(),
                                    sample_subset=rows.astype(np.uint32))
        for a in range(0, m, chunk):
            k = min(chunk, m - a)
            b = buf[:k]
            reader.read_range(a, a + k, b)
            obs = b >= 0                                    # missing calls are -9
            mu0 = np.where(obs, b, 0).sum(axis=1, dtype=np.int64) / obs.sum(axis=1)
            j_na, i_na = np.nonzero(~obs)
            b[j_na, i_na] = np.rint(mu0[j_na]).astype(np.int8)
            P.write(col, np.ascontiguousarray(b.T))         # (n, k); chunks need not align with words
            col += k
        reader.close()

    snp_chrom = np.repeat(np.arange(len(pgen_prefixes)), m_list)
    snp_idx = np.concatenate([np.arange(m) for m in m_list])
    return P, snp_chrom, snp_idx


def additive_kernel(P, chunk_cols=16):
    """K_A = Z Z' / m as an (n, n) LinearOperator on packed genotypes (fastg).

    Z = (G - 2p) / sqrt(2pq) (HWE standardization, p from the data), m = number of
    polymorphic SNPs; monomorphic SNPs get weight 0.  K @ B for B of shape (n,) or (n, k).
    A wide B is processed chunk_cols columns at a time: the result is the same and the
    products stay in cache.  Threads: numba.set_num_threads.
    """
    Z = fastg.StandardizedOperator(P, scale="hwe")
    n = Z.shape[0]
    m_used = int((Z.scale > 0).sum())

    def f(B):
        B = np.asarray(B, dtype=np.float64)
        B2 = B.reshape(n, -1)
        out = np.empty_like(B2)
        for a in range(0, B2.shape[1], chunk_cols):
            out[:, a:a + chunk_cols] = Z @ (Z.T @ B2[:, a:a + chunk_cols])
        out /= m_used
        return out.reshape(B.shape)

    op = spla.LinearOperator((n, n), matvec=f, matmat=f, rmatvec=f, rmatmat=f, dtype=np.float64)
    op.m_used = m_used
    return op


def code_values(P):
    """Per-SNP values of the additive and the dominance code, for fastg.CodedOperator.

    Returns (val_A, val_D, m_used), val_* of shape (m, 3) = value for genotype 0, 1, 2:
      additive   (g - 2p) / sqrt(2pq)        (HWE standardization)
      dominance  -p/q, 1, -q/p               (GCTA / Zhu et al. 2015)
    p is the allele frequency in the data; monomorphic SNPs get zeros in both and are not
    counted in m_used.
    """
    n, m = P.shape
    cnt = P.code_counts().astype(np.float64)                # (m, 3): individuals with g = 0, 1, 2
    p = (cnt[:, 1] + 2 * cnt[:, 2]) / (2 * n)
    used = (p > 0) & (p < 1)
    pu, qu = p[used], 1 - p[used]
    val_A, val_D = np.zeros((m, 3)), np.zeros((m, 3))
    val_A[used] = (np.arange(3)[None, :] - 2 * pu[:, None]) / np.sqrt(2 * pu * qu)[:, None]
    val_D[used] = np.c_[-pu / qu, np.ones(len(pu)), -qu / pu]
    return val_A, val_D, int(used.sum())


def additive_dominance_kernels(P, chunk_cols=16):
    """B -> [K_A B, K_D B] on packed genotypes (fastg.CodedOperator), sharing one pass over P.

    K_A = Z Z' / m and K_D = D D' / m with the codes of code_values.  The adjoint pass
    (sums of B over the individuals with genotype 1 and with genotype 2) does not depend
    on the coding, so it is done once and used for both Z' B and D' B; then one forward
    pass each: 3 passes instead of 4.  B of shape (n,) or (n, k); a wide B is processed
    chunk_cols columns at a time.  Needs the fastg version with CodedOperator.
    """
    val_A, val_D, m_used = code_values(P)
    ZA, ZD = fastg.CodedOperator(P, val_A), fastg.CodedOperator(P, val_D)
    n = P.n

    def both(B):
        B = np.asarray(B, dtype=np.float64)
        B2 = B.reshape(n, -1)
        KA, KD = np.empty_like(B2), np.empty_like(B2)
        for a in range(0, B2.shape[1], chunk_cols):
            Bc = B2[:, a:a + chunk_cols]
            s1, s2 = ZA.genotype_sums(Bc)                   # shared pass
            total = Bc.sum(axis=0)
            KA[:, a:a + chunk_cols] = ZA @ ZA.adjoint_from_sums(s1, s2, total)
            KD[:, a:a + chunk_cols] = ZD @ ZD.adjoint_from_sums(s1, s2, total)
        KA /= m_used
        KD /= m_used
        return [KA.reshape(B.shape), KD.reshape(B.shape)]

    both.m_used = m_used
    return both

_DIGIT = ((np.arange(243)[:, None] // 3 ** np.arange(5)[None, :]) % 3).astype(np.int64)   # (243, 5): genotype at position d of a byte


@njit(nogil=True, cache=True)
def _unpack_values(words, cols, val, digit, out):
    """out[c, i] = val[c, g], g = genotype of person i at SNP cols[c], read from ternary packed words.

    words: (ceil(m / 40), n) uint64; one byte = 5 SNPs as a base-3 number.  val: (len(cols), 3).
    """
    n = words.shape[1]
    tab = np.empty(243, val.dtype)
    for c in range(cols.shape[0]):
        j = cols[c]
        row = words[j // 40]
        pos = j % 40
        shift = np.uint64(8 * (pos // 5))
        d = pos % 5
        for b in range(243):                                  # value of this SNP for every possible byte
            tab[b] = val[c, digit[b, d]]
        for i in range(n):
            out[c, i] = tab[np.int64((row[i] >> shift) & np.uint64(255))]


def unpack_columns(P, cols):
    """Genotypes of the SNPs cols of a ternary P, as an (n, len(cols)) int8 array."""
    cols = np.asarray(cols, dtype=np.int64)
    out = np.empty((len(cols), P.n), dtype=np.int8)
    _unpack_values(P.words, cols, np.tile(np.arange(3, dtype=np.int8), (len(cols), 1)), _DIGIT, out)
    return np.ascontiguousarray(out.T)


@njit(nogil=True, cache=True)
def _decode_tile(words, gcols, tabs, a, b, i0, L, Z):
    """Z[c - a, i] = standardized value of gene SNP c (a <= c < b) for person i0 + i, i < L.

    gcols[c]: column of the SNP in P; tabs[c]: (243,) its standardized value for every possible byte.
    """
    for c in range(a, b):
        j = gcols[c]
        row = words[j // 40]
        shift = np.uint64(8 * ((j % 40) // 5))
        tab = tabs[c]
        z = Z[c - a]
        for i in range(L):
            z[i] = tab[np.int64((row[i0 + i] >> shift) & np.uint64(255))]


@njit(parallel=True, nogil=True, cache=True)
def _gxg_apply(words, gcols, goff, tabs, B, out, Tloc, T, tile, hw, threads, maxg):
    """out = H (H' B), H = (n, pairs) all within-gene pair products z_j o z_k.  Not scaled by 1/(P c).

    The people are cut into tiles and every thread owns a run of tiles.  For one tile the thread walks through the
    genes, decodes Z_g for the tile from the packed words and writes the pair products into a (hw, tile) buffer
    that stays in cache; a full buffer goes to BLAS at once.  Two sweeps over the people, because H' B is a sum
    over all of them:  1. T = H' B,  2. out = H T.
    B, out: (n, k) float64.  gcols, tabs: SNP columns and value tables of all genes, one gene after the other;
    goff: start of every gene in gcols.  Work space: Tloc (threads, pairs, k) and T (pairs, k).  All float64.
    """
    n, k = B.shape
    G = goff.shape[0] - 1
    npairs = T.shape[0]
    ntiles = (n + tile - 1) // tile
    parts = min(threads, ntiles)
    for p in prange(parts):                                   # sweep 1: T = H' B, one partial sum per thread
        Z = np.zeros((maxg, tile))                            # Z_g' of one tile
        Bt = np.zeros((tile, k))                              # the tile's rows of B
        Hb = np.zeros((hw, tile))                             # pair products of one tile
        tmp = np.empty((hw, k))
        Tl = Tloc[p]
        Tl[:, :] = 0
        for c in range(p * ntiles // parts, (p + 1) * ntiles // parts):
            i0 = c * tile
            L = min(n, i0 + tile) - i0
            for i in range(L):
                for q in range(k):
                    Bt[i, q] = B[i0 + i, q]
            for i in range(L, tile):                          # last tile: rows past the end count as zero
                for q in range(k):
                    Bt[i, q] = 0
            w = 0                                             # rows of Hb in use
            pr0 = 0                                           # pair index of Hb[0]
            for g in range(G):
                a, b = goff[g], goff[g + 1]
                mg = b - a
                _decode_tile(words, gcols, tabs, a, b, i0, L, Z)
                for j in range(mg - 1):
                    zj = Z[j]
                    for kk in range(j + 1, mg):
                        zk = Z[kk]
                        hrow = Hb[w]
                        for i in range(L):
                            hrow[i] = zj[i] * zk[i]
                        w += 1
                        if w == hw:
                            np.dot(Hb, Bt, tmp)
                            Tl[pr0:pr0 + w] += tmp
                            pr0 += w
                            w = 0
            if w:
                np.dot(Hb[:w], Bt, tmp[:w])
                Tl[pr0:pr0 + w] += tmp[:w]
    for pr in prange(npairs):                                 # add the threads up
        for q in range(k):
            s = 0.0
            for p in range(parts):
                s += Tloc[p, pr, q]
            T[pr, q] = s
    for p in prange(parts):                                   # sweep 2: out = H T
        Z = np.zeros((maxg, tile))
        Hb = np.zeros((hw, tile))
        ot = np.empty((tile, k))                              # the tile's rows of out
        tmp = np.empty((tile, k))
        for c in range(p * ntiles // parts, (p + 1) * ntiles // parts):
            i0 = c * tile
            L = min(n, i0 + tile) - i0
            ot[:, :] = 0
            w = 0
            pr0 = 0
            for g in range(G):
                a, b = goff[g], goff[g + 1]
                mg = b - a
                _decode_tile(words, gcols, tabs, a, b, i0, L, Z)
                for j in range(mg - 1):
                    zj = Z[j]
                    for kk in range(j + 1, mg):
                        zk = Z[kk]
                        hrow = Hb[w]
                        for i in range(L):
                            hrow[i] = zj[i] * zk[i]
                        w += 1
                        if w == hw:
                            np.dot(Hb.T, T[pr0:pr0 + w], tmp)
                            ot += tmp
                            pr0 += w
                            w = 0
            if w:
                np.dot(Hb[:w].T, T[pr0:pr0 + w], tmp)
                ot += tmp
            for i in range(L):
                for q in range(k):
                    out[i0 + i, q] = ot[i, q]


def gxg_kernel(P, gene_sets, c=None, tile=256, hw=96):
    """Within-gene additive-by-additive kernel as a LinearOperator W, on packed genotypes.  ('GxG')

        W = 1/(P c) * sum_g sum_{j<k} h_jk h_jk',   h_jk = z_j o z_k,   z = (g - 2p) / sqrt(2pq)

    P = number of within-gene SNP pairs, c = c-hat = 1 + (1/P) sum_g sum_{a<b} R_ab s_a s_b (s = mean of z^3)
    unless c is given.  z uses the allele frequencies of the samples in P.
    Monomorphic SNPs are dropped from their genes; genes left with < 2 SNPs are dropped.
    Nothing n-sized is stored besides P: the gene SNPs are decoded from P on every apply, a tile of people at a
    time (see _gxg_apply).  Everything is float64.  Threads: numba.get_num_threads(); BLAS should be single-threaded.

    P: ternary fastg.PackedGenotypes (no missing calls).  gene_sets: column indices of P, from read_gene_sets.
    tile: people per tile; hw: pair products per buffer (both sized for the CPU cache).
    Returns W: (n, n) LinearOperator; W @ B for (n,) or (n, k).  Attributes W.P, W.n_genes, W.c.
    """
    if P.base != 3:
        raise ValueError("gxg_kernel needs the ternary encoding")
    n = P.n
    words = P.words

    def setup(cols):
        cols = np.asarray(cols, dtype=np.int64)
        Gg = unpack_columns(P, cols)
        p = Gg.mean(axis=0, dtype=np.float64) / 2
        ok = (p > 0) & (p < 1)
        cols, p, Gg = cols[ok], p[ok], Gg[:, ok]
        if len(cols) < 2:
            return None
        Zd = (Gg - 2 * p) / np.sqrt(2 * p * (1 - p))
        s = (Zd ** 3).mean(axis=0)
        Zs = Zd @ s
        cross = (Zs @ Zs - (Zd * Zd).sum(axis=0) @ (s * s)) / n                                # sum_{a != b} R_ab s_a s_b
        val = (np.arange(3)[None, :] - 2 * p[:, None]) / np.sqrt(2 * p * (1 - p))[:, None]     # (mg, 3): z for g = 0, 1, 2
        d = (cols % 40) % 5                                                                    # position inside the byte
        tab = np.take_along_axis(val, _DIGIT[:, d].T, axis=1)                                  # (mg, 243): z for every byte
        return cols, tab, cross

    with ThreadPoolExecutor(numba.get_num_threads()) as ex:
        genes = [g for g in ex.map(setup, gene_sets) if g is not None]
    if not genes:
        raise ValueError("no gene with >= 2 polymorphic SNPs")
    m_g = np.array([len(g[0]) for g in genes])
    goff = np.concatenate([[0], np.cumsum(m_g)]).astype(np.int64)
    n_pairs = int((m_g * (m_g - 1) // 2).sum())
    gcols = np.concatenate([g[0] for g in genes])
    tabs = np.ascontiguousarray(np.concatenate([g[1] for g in genes]))
    if c is None:
        c = 1.0 + sum(g[2] for g in genes) / (2.0 * n_pairs)
        if not c > 0:
            raise ValueError(f"c-hat = {c!r} is not positive; check the SNP filter")
    maxg = int(m_g.max())
    n_genes = len(genes)
    del genes

    def f(B):
        B = np.asarray(B, dtype=np.float64)
        B2 = np.ascontiguousarray(B.reshape(n, -1))
        k = B2.shape[1]
        threads = numba.get_num_threads()
        out = np.empty((n, k))
        Tloc = np.empty((threads, n_pairs, k))
        T = np.empty((n_pairs, k))
        _gxg_apply(words, gcols, goff, tabs, B2, out, Tloc, T, tile, hw, threads, maxg)
        out /= n_pairs * c
        return out.reshape(B.shape)

    W = spla.LinearOperator((n, n), matvec=f, matmat=f, rmatvec=f, rmatmat=f, dtype=np.float64)
    W.P, W.n_genes, W.c = n_pairs, n_genes, c
    return W