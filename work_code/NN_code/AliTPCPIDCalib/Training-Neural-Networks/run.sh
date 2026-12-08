#!/bin/bash
# screen -S mingze_training_task

python3 Training.py 2>&1 | tee ./Log/$(date "+%Y-%m-%d_%H-%M").log
# cp -r output/LHC24/$pass/$period/networks/network_full /home/common/TPCPID_calib/pp/$pass/$period/
