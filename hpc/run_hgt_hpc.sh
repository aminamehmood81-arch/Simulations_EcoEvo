#!/bin/bash
# run_hgt_hpc.sh
# Author: Amina Mehmood (written with Claude)
# Runs HGT_hpc.R as an array job: 100 jobs, each one (h, s) combination x 20 replicates.
# Course workflow (as Part 1): HGT_hpc.R and this file sit in $HOME/run_files on the HPC.
# James's advice after Part 1: run in $TMPDIR (fast local disk on the compute node), then
# copy the results back to $HOME, so the jobs don't overload the shared drive.
# Submit from $HOME/run_files:   qsub -J 1-100 run_hgt_hpc.sh
# Results: $HOME/run_files/results/hgt_hpc/job_001.rds ... job_100.rds

#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=1:mem=1gb
module load R/4.5.1-gfbf-2025a

cd $TMPDIR                                   # fast local disk on the compute node
cp $HOME/run_files/HGT_hpc.R .
echo "R is about to run (job $PBS_ARRAY_INDEX) in $(pwd)"
Rscript HGT_hpc.R                            # job number comes from PBS_ARRAY_INDEX
echo "R has finished running (job $PBS_ARRAY_INDEX)"

mkdir -p $HOME/run_files/results/hgt_hpc     # copy this job's result file back to $HOME
cp results/hgt_hpc/*.rds $HOME/run_files/results/hgt_hpc/