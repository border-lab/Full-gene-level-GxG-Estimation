#!/bin/bash
# Job script: fit MC-REML on ONE real phenotype.  Submitted by MCREML_pipeline.sh, e.g.
#   sbatch run_MCREML.sh --trait body_BMIz --chroms 22 --components A --verbose
# All arguments are passed unchanged to run_MCREML.py.
source /home/ziyanzha/miniforge3/etc/profile.d/conda.sh
conda activate tfenv

# The kernel products run on packed genotypes (fastg, numba threads, --threads).
# BLAS is only used for small products (covariate projection), 1 thread is enough.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYTHONUNBUFFERED=1      # write the log as it goes

# fastg is used from its source tree; numba needs a writable cache (/cluster-home is read-only here)
export PYTHONPATH=/cluster-home/ziyanzha/fastg_dominance/src:$PYTHONPATH
export NUMBA_CACHE_DIR=/dbgap/martinzh_ukb16549/ziyanzha/numba_cache
export NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
mkdir -p $NUMBA_CACHE_DIR

CODE=/cluster-home/ziyanzha/Pipeline_Code_ADGXG_advance
cd $CODE                       # so Python finds Function_input / Function_estimation
python3 $CODE/run_MCREML.py --threads ${SLURM_CPUS_PER_TASK:-1} "$@"