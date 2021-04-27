#!/bin/bash

# submit this script with 
# ~$ qsub job_CO2.sh

# number of cores and required memory are changed by python script by
#  calling
# ~$ qsub -l nodes=1:new:ppn=nthreads -l mem=memory job_CO2.sh

#PBS -l nodes=1:new:ppn=1
#PBS -l mem=2g
#PBS -l walltime=9999:00:00

echo This calculation was done on
less $PBS_NODEFILE

#Remember the submit directory for later
SbmtDir=$PBS_O_WORKDIR

#THIS SCRIPT IS BEING EXECUTED ON THE NODE, ALL THE I/O SHOULD USE LOCAL DISC
#DRIVE /SCRATCH
# Here, we create the scratch directory for the job, copy all the data from
# submit directory there, and move there to execute the calculation
export SCRATCH=/scratch/$USER/$PBS_JOBID
#export MY_LOG=log_$PBS_JOBID.txt
mkdir -p $SCRATCH
cp -r $SbmtDir/* $SCRATCH/.
cd $SCRATCH
CurrDir=$PWD

# set no limits for STACK size
ulimit -s unlimited

# set the intel compiler and MKL environment variables
module load intel

# set the number of threads available for multi-threaded MKL routines
#export MKL_NUM_THREADS=4

# HERE COMES THE ACTUAL CALCULATION - CALL OF THE MAIN BINARY ETC.

#export OMP_NUM_THREADS=5
~/projects/CO2/dynamCO2/release_build/dynamCO2_exe config.dt > main_log.txt 2>&1

# DON'T FORGET TO REMOVE AUX. FILES BEFORE COPYING DATA BACK TO $HOME 

# COPY THE RESULTS BACK TO THE SUBMIT DIR IN $HOME
cd $CurrDir
cp -r * $SbmtDir/. && rm -rf *
cd $SbmtDir

# CLEAN THE SCRATCH
rmdir $SCRATCH && echo "scratch cleaned"

