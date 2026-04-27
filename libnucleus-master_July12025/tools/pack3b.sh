#!/usr/bin/env bash
#SBATCH -A jinshaoliang
#SBATCH --partition=c128m512
#SBATCH --job-name=pack3b
#SBATCH --output=log/pack3b.%j.%N.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --get-user-env

int_file=/home_data/public/jinshaoliang/2b/n3lo_srg1.8_hw16_N12.minipack
fmt3b=boost
tb_file=/home_data/public/szhang/3BME/1.8_2.0/394/hw16_N12_Nmax12_Jcut9/mulpack_serial.dat
E3max=12
tb_param=12,12
output=data/3b/hw16_N12_E3max12.no2b

./build/pack3b \
    2b_file=$int_file \
    fmt3b=$fmt3b \
    3b_file=$tb_file \
    3b_param=$tb_param \
    E3max=$E3max \
    output=$output
