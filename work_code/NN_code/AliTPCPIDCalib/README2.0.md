# AliTPCPIDCalib

## Overview
**AliTPCPIDCalib** is a calibration framework for TPC PID quality control and analysis in the ALICE experiment.

## BB and NN Contributors
- **Jifeng Deng** (jifeng.deng@cern.ch)
- **Liang Dong**  (liang.dong@cern.ch)
- **Yixin Fan**   (yixin.fan@cern.ch)   //write this "README2.0.md"
- **Xiaozhi Bai** (xiaozhi.bai@cern.ch)

## How to Run the BB Fit

The **BB Fit** process can be executed using `AliPIDBBFit` with the following steps:

### step 1
Go to the path where the downloaded data is located, use the script `tarfile.sh` to extract the files. If the run period changes, you need to modify 'target_filename' in the `tarfile.sh`.

Run `./tarfile.sh`,produce 'extracted_files.txt', then merge root files--hadd SkimmedTree_UpdatednSigmaAndExpdEdx_Single_LHC26ac_apass1.root@extracted_files.txt

### step 2
Enter processor/AliPIDBBFit; all subsequent processing will be carried out here.

Go to /macros and modify the 'input_data_file'

Return to AliPIDBBFit. If the run period changes, go to /src and modify the corresponding parts in `PCPIDBBFIT.h`and `TPCPIDQC.h`

### step 3
Make sure the current working directory is /AliPIDBBFit, modify `runAna.sh` to run QC. Run `./runAna.sh`,the log is output.log.

The generated figures are located in /figurePlots/LHC26ai_apass1 under the current path.

In /puritycheck, find the figures with "vs run" and compare whether the mean and sigma are consistent across the runs. If they are inconsistent, find the corresponding particle and run under /run_by_runcheck/Fitgrafs to check the data distribution.

!!If a certain run is found to have problems, you need to go back to step 1 delete the corresponding run from extracted_files.txt, then run hadd, and repeat steps 2 and 3.

### step 4
Make sure the current working directory is /AliPIDBBFit, modify `runAna.sh` to run BBFIT. Run `./runAna.sh`,the log is Fit.log.

After completion, you will get /BBfit under figurePlots/LHC26ai_apass1, check the file GraphFitdEdxvsBGLHC26ai_apass1.pdf in that directory.

Under /AliPIDBBFit/outputFits, there are the BB parameters obtained from the fit.

Put the fitted BB parameters together with the root file merged in step 1 into the specified directory as input for the NN.



## How to Run the NN part

The **NN part** process can be executed using `AliTPCPIDCalib` with the following steps:

### step 1
Enter the working directory /AliTPCPIDCalib and confirm that the BB parameters and root file from BBFit are usable.

Modify the 'root_file' path in /AliTPCPIDCalib/config.json

### step 2
Just Run `./run.sh`. You can use the following command: `nohup bash -c "time ./run.sh" > nohup.log 2>&1 &`, to record the running time and output the run log.

You will get plots under the path 'tpc_work/training-output/LHC26ai/apass1'; download the results in it and organize them.


## Requirements
ROOT framework
CMake (version ≥ 3.10)
C++ compiler with C++17 support
Python environment

## Project Structure

## AliTPCPIDCalib

│── include/             # Header files
│── src/                 # Source code
│── macros/              # ROOT macros
│── build/               # Build directory
│── runAna.sh            # Execution script
│── CMakeLists.txt       # CMake configuration
│── README2.0.md         # Project documentation


