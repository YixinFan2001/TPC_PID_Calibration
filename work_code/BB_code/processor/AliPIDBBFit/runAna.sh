cd build ;
rm -rf *;
cmake ../;
#make;
make > build.log 2>&1;
cd ../ ;

#root -l -b -q macros/runAliPIDQC.C > output.log 2>&1
nohup root -l -b -q macros/runAliPIDQC.C > output.log 2>&1 &
#nohup root -l -b -q macros/runAliPIDBBFit.C > Fit.log 2>&1 &
#nohup root -l -b -q macros/runAliPIDSN.C > shift.log 2>&1 &
