#!/usr/bin/env bash

left_state=1
right_state=3
op1b=./result/E2_1b.dat
op2b=./result/E2_2b.dat
logfile=../kshell/work/log_Ne24.txt

./build/ktransit -l $left_state -r $right_state opfile=$op1b,$op2b logfile=$logfile