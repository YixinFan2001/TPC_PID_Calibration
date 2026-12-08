"""
File: SysOps.py
Author: Mingze Li
Email: Mingze.li@cern.ch
Date: 19/02/2025
version: 1.0.0
"""

import sys
import os
import json

class run_job(object):

    def __init__(self,configs):
        super().__init__()
        self.configs_dir = configs.name
        self.CONF = json.load(configs)

    def run(self, dir_ops):

        work_dir = dir_ops.get_work_dir()
        os.chdir(work_dir)
        try:
            os.system(f"python3 {work_dir}/train.py -locdir {work_dir} -trm MEAN 2>&1 | tee mean_traing.log")
        except:
            print("Error in running the MEAN training!")
            sys.exit(1)
        try:
            os.system(f"python3 {work_dir}/train.py -locdir {work_dir} -trm SIGMA 2>&1 | tee sigma_traing.log")
        except:
            print("Error in running the SIGMA training!")
            sys.exit(1)
        try:
            os.system(f"python3 {work_dir}/train.py -locdir {work_dir} -trm FULL 2>&1 | tee full_traing.log")
        except:
            print("Error in running the FULL training!")
            sys.exit(1)


if __name__ == "__main__":

    configs_file = open("/home/mingze/work/pid_calib/my_nn_work/Training-Neural-Networks/config.json", "r")

    dir_ops = run_job(configs_file)

    # dir_ops.run()
