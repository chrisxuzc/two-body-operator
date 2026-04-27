#!/usr/bin/env bash
#SBATCH -A jinshaoliang
#SBATCH --partition=c128m512
#SBATCH --job-name=gmbpt
#SBATCH --output=log/gmbpt.%j.%N.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --get-user-env

mbpt_order=mixed

int_format=dump
sp_file=data/ghf/n3lo2N_n2lo3N_orb.dat
int_file=result/hf/O16_A16_hw16_N12_E3max12.cdump

output_dir=result/gsm/O16_A16/

shift1b=-20
shift2b=-40

core=O16
valence_space="p(@p),n(0d5/2),n(1-19s1/2),n(0-19d3/2)"
pole_orbits="p(@p),n(0d5/2),n(1s1/2),n(11d3/2)"


declare -A ops
# ops[E1]=E1.dat
# ops[M2]=M2.dat

operators=""
for key in "${!ops[@]}"; do
    operators="${operators}${key}=${ops[$key]},"
done

build_dir=build
executable=gmbpt_argp

./${build_dir}/${executable} \
    order=${mbpt_order} \
    shift1b=${shift1b} \
    shift2b=${shift2b} \
    int_format=${int_format} \
    sp_file=${sp_file} \
    int_file=${int_file} \
    output_dir=${output_dir} \
    core=${core} \
    valence_space=${valence_space} \
    pole_orbits=${pole_orbits} \
    operators=${operators}
