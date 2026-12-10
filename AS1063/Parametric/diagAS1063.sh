#!/bin/bash
#PBS -q workq
#PBS -N diagAS1063_Parametric_20261201
#PBS -l nodes=comp1:ppn=1
#PBS -V

LOGNAME="AS1063_Parametric_20261201_analyse"

exec > "/home/arnav/Parametric/logfiles/logfiles/${LOGNAME}.log" 2> "/home/arnav/Parametric/logfiles/errfiles/${LOGNAME}.err"

cd /home/arnav/Parametric/Parametric-modelling-galactic-clusters/AS1063/Parametric

~/.juliaup/bin/julia --project=/home/arnav/UpdatedLensFactoryEnv analyseAS1063.jl
