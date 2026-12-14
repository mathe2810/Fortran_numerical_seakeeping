#!/bin/bash
## Run the 2D BEM solver
##   ./run.sh                -> uses run/input.nml
##   ./run.sh myCase.nml     -> uses run/myCase.nml
##   Results (*.dat) and the screen output (appBEM2D.log) are written in run/
##
##   Namelists of the input file:
##     &section  nb, h0, sig1, sig2, ogd, kzzb, nTPlus   (body section)
##     &waves    kStart, kEnd, nK                        (wave number K*B/2 range)
##     &output   nPrint                                  (extra prints)

EXE=bin/appBEM2D
INPUT=${1:-input.nml}

if [ ! -x ${EXE} ]; then
    echo "Executable not found, run ./cbuild.sh first"
    exit 1
fi

cd run
../${EXE} ${INPUT} > appBEM2D.log
echo "Done. Results in run/"
ls *.dat
