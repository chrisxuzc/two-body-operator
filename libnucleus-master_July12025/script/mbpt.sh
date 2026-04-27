#!/usr/bin/env bash
#SBATCH -A jinshaoliang
#SBATCH --partition=c128m512
#SBATCH --job-name=mbpt
#SBATCH --output=log/mbpt.%j.%N.out
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --get-user-env

mbpt_order=3-3

int_file=result/hf/O16_A16_hw16_N12_E3max12.rdump

output_dir=result/mbpt/O16_A16/

shift1b=-20
shift2b=-40

isotope=C16
core=O16
valence_space="p(@p),n(@sd)"

declare -A ops
# ops[E1]=E1.dat
# ops[M2]=M2.dat

operators=""
for key in "${!ops[@]}"; do
    operators="${operators}${key}=${ops[$key]},"
done

build_dir=build
executable=mbpt_argp

./${build_dir}/${executable} \
    order=${mbpt_order} \
    shift1b=${shift1b} \
    shift2b=${shift2b} \
    int_file=${int_file} \
    output_dir=${output_dir} \
    isotope=${isotope} \
    core=${core} \
    valence_space=${valence_space} \
    operators=${operators}
