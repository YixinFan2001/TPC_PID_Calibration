# AliTPCPIDCalib

## Overview
**AliTPCPIDCalib** is a calibration framework for TPC PID quality control and analysis in the ALICE experiment.

## Main Contributors
- **Meiyi Chen** (meiyi.chen@cern.ch)
- **Mingze Li** (mingze.li@cern.ch)
- **Yiping Wang** (yiping.wang@cern.ch)
- **Xiaozhi Bai** (xiaozhi.bai@cern.ch)

## How to Run the BB Fit

The **BB Fit** process can be executed using `AliPIDBBFit` with the following steps:

### **Manual Execution**
```sh
cd build
rm -rf *
cmake ../
make
cd ../
root -l -b -q macros/runAliPIDQC.C


## Using the runAna.sh Script

```sh
./runAna.sh

## Requirements
ROOT framework
CMake (version ≥ 3.10)
C++ compiler with C++17 support


## Project Structure

## AliTPCPIDCalib

│── include/          # Header files
│── src/              # Source code
│── macros/           # ROOT macros
│── build/            # Build directory
│── runAna.sh         # Execution script
│── CMakeLists.txt    # CMake configuration
│── README.md         # Project documentation


