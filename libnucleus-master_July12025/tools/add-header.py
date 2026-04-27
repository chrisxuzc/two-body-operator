import argparse

database = {
    "weiming":
    {
        "C032M0128G": {
            "nodes": ["*"] * 140,
            "cpus": 32,
        },
    },
    "p7":
    {
        "normal":
        {
            "nodes": ["master", "node1", "node2", "node3", "node4"],
            "cpus": 128,
        },
        "compute_C":
        {
            "nodes": ["node13", "node14"],
            "cpus": 96,
        },
        "compute_A":
        {
            "nodes": ["node17", "node18", "node19", "node20"],
            "cpus": 28,
        }
    },
    "xian":
    {
        "xahcnormal":
        {
            "nodes": ["*"] * 568,
            "cpus": 64,
        },
    }
}

hostmap = {
    "master" : "p7",
    "wm1-login01.hpc.pku.edu.cn": "weiming",
}

template = \
    '''#!/bin/bash
#SBATCH -o slurm-%j-%N.out
#SBATCH --partition={partition}
#SBATCH --qos=low
#SBATCH -J {jobname}
#SBATCH --nodes={nodes}
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task={threads}
'''


if __name__ == '__main__':
    args = argparse.ArgumentParser(description="添加slurm头")
    # args.add_argument("-p", type=str, default='*', help="partition")
    args.add_argument("file", type=str, help='script file to add header')
    args = args.parse_args()
    
    with open(args.file, 'r', encoding='utf-8') as fp:
        data = fp.read()
        head = template.format(partition="*", jobname="kshell", nodes="1", threads="32")

        data = head + data

        with open(args.file, 'w', encoding='utf-8') as f:
            f.write(data)