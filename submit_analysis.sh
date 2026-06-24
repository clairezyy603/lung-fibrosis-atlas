#!/bin/bash
#$ -S /bin/bash
#$ -l h_rt=04:00:00
#$ -l mem_free=64G
#$ -pe smp 2
#$ -cwd
#$ -j y
#$ -o logs/analysis_out.txt

source ~/.bashrc
conda activate lungfibrosis
cd ~/lungfibro
python run_analysis_cellbender.py
