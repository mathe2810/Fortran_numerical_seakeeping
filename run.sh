#!/bin/bash
## Run the 2D BEM solver on run/input.txt
##   Results (*.dat) and the screen output (appBEM2D.log) are written in run/
##
##   input.txt:
##     line 1 : NB  H0  SIG1  SIG2   (panels, B/2/D, section area ratios right/left)
##     line 2 : nTPlus               (extra points on the waterline, NT = NB + nTPlus)
##     line 3 : kStart  kEnd  nK     (wave number K*B/2 range)

EXE=bin/appBEM2D

if [ ! -x ${EXE} ]; then
    echo "Executable not found, run ./cbuild.sh first"
    exit 1
fi

cd run
../${EXE} < input.txt > appBEM2D.log
echo "Done. Results in run/"
ls *.dat
