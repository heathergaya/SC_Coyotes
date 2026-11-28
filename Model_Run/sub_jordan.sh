#!/bin/bash
#SBATCH --job-name=waic_fast				# Job name
#SBATCH --partition=batch    				# Partition name
#SBATCH --mail-type=ALL 				# e-mail me when anything happens
#SBATCH --mail-user=heg08492@uga.edu  			# my email to send things to
#SBATCH --ntasks=1					# Run a single task
#SBATCH --cpus-per-task=3				# I want to run this in parallel on 3 cores
#SBATCH --mem=5gb   					# I’m requesting memory
#SBATCH --time=170:00:00   				# max run time in hours:mins:seconds max is 7 days for batch partition
#SBATCH --output=%x_%j.out 				# name of output log (not your model output!)
#SBATCH --error=%x.%j.err			# name of error log 
#SBATCH --constraint=EDR				# this is because of the version of R I'm using
#SBATCH --array=1-1200                      # Values that "Start" can take AKA each model
 
cd $SLURM_SUBMIT_DIR					# submit my request

module load R/4.3.1-foss-2022a	 			# load R

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK 		#tell it how to run the parallel stuff

R CMD BATCH "--args Start=$SLURM_ARRAY_TASK_ID" SCcoyote_SECR_sexid_publication.R   				# Run my R script
