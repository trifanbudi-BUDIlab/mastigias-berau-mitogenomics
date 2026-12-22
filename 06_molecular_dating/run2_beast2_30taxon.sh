#!/usr/bin/env bash
#SBATCH --job-name=beast2_r2
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/data/users/fscitfbu/jellyfish_mitogenome/logs/beast2_r2_%j.out
#SBATCH --error=/data/users/fscitfbu/jellyfish_mitogenome/logs/beast2_r2_%j.err

set -euo pipefail
export PATH="/data/users/fscitfbu/miniforge3/envs/mitogenome/bin:${PATH}"
cd /data/users/fscitfbu/jellyfish_mitogenome/divergence_time/beast2_strategy3_30taxa
beast -threads 8 -resume -prefix run2_ Mastigias_30taxa_Strategy3_BEAST2.xml
