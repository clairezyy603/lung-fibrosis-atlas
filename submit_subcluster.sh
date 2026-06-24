#!/bin/bash
#$ -S /bin/bash
#$ -l h_rt=04:00:00
#$ -l mem_free=128G
#$ -pe smp 4
#$ -cwd
#$ -j y
#$ -o /wynton/home/phe/czhang/lungfibro/logs/subcluster_mac.txt

source ~/.bashrc
conda activate lungfibrosis
cd ~/lungfibro
python subcluster_mac.py
