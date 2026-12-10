#!/bin/bash
#PBS -q workq
#PBS -N pm_AS1063_test0_chi1
#PBS -l nodes=comp1:ppn=8
#PBS -V

LOGNAME="AS1063_test0_chi1"

exec > "/home/arnav/Parametric/logfiles/logfiles/${LOGNAME}.log" 2> "/home/arnav/Parametric/logfiles/errfiles/${LOGNAME}.err"

cd /home/arnav/Parametric/Parametric-modelling-galactic-clusters/AS1063/Parametric

~/.juliaup/bin/julia --project=/home/arnav/UpdatedLensFactoryEnv -t 8 fitAS1063.jl
