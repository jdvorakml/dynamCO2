#!/bin/bash

# submit this script with 
# ~$ sbatch job_CO2_slurm.sh

# number of cores and required memory are changed by python script by
#  calling
# ~$ sbatch --cpus-per-task=nthreads --mem=mem --time=time job_CO2_slurm.sh

#SBATCH --job-name dynamCO2
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=jan.dvorak@utf.mff.cuni.cz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --hint=nomultithread

# set no limits for STACK size
ulimit -s unlimited

# set the intel compiler and MKL environment variables
module load intel

# set the number of threads available for multi-threaded MKL routines
#export MKL_NUM_THREADS=4

# HERE COMES THE ACTUAL CALCULATION - CALL OF THE MAIN BINARY ETC.

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

~/projects/CO2/dynamCO2/release_build/dynamCO2_exe config.dt > main_log.txt 2>&1

