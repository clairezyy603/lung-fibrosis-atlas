#!/bin/bash
#$ -S /bin/bash
#$ -q gpu.q
#$ -pe smp 1
#$ -l h_rt=48:00:00
#$ -l mem_free=64G
#$ -l hostname=!msg-iogpu13&!msg-iogpu12
#$ -cwd
#$ -j y
#$ -o logs/scvi_cellbender_out.txt

source ~/.bashrc
conda activate lungfibrosis
export CUDA_VISIBLE_DEVICES=$SGE_GPU
cd ~/lungfibro
python train_scvi_cellbender.py
