#!/bin/bash
#$ -S /bin/bash
#$ -l h_rt=12:00:00
#$ -l mem_free=128G
#$ -pe smp 4
#$ -cwd
#$ -j y
#$ -o /wynton/home/phe/czhang/lungfibro/logs/preprocess_241.txt

source ~/.bashrc
conda activate lungfibrosis
cd ~/lungfibro
python preprocess_241.py
