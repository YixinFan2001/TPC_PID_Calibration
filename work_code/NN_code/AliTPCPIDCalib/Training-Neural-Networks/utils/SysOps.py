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


class DirOps(object):

    def __init__(self, configs_file):
        super().__init__()

        self.configs_dir = configs_file.name
        self.CONF = json.load(configs_file)
        self.execution_mode = self.CONF["network"]["execution_mode"]
        self.num_networks = self.CONF["network"]["num_networks"]


    def read_file(self):
        #get the root file
        root_files = self.CONF["directories"]["input_dir"] + self.CONF["directories"]["root_file"]
        print(f"Trying to find {root_files}")
        if not os.path.exists(root_files):
            print("Root file does not exist!")
            sys.exit(1)
        
        self.period, self.apass = root_files.split('_')[-2], root_files[:-5].split('_')[-1]
        #get the absolute path of the root file
        self.tree_dir = root_files

        return self.tree_dir, self.period, self.apass
    
    def make_dir(self):

        output_dir = self.CONF["directories"]["output_dir"]
        os.makedirs(f"{output_dir}/{self.period}/{self.apass}", exist_ok=True)
        self.work_dir = os.path.abspath(f"{output_dir}/{self.period}/{self.apass}")
        os.makedirs(f"{self.work_dir}/plot", exist_ok=True)
        os.makedirs(f"{self.work_dir}/training_data", exist_ok=True)
        os.makedirs(f"{self.work_dir}/networks", exist_ok=True)

        if ("RUN12" in self.execution_mode):
            os.makedirs(self.work_dir+'/networks/network_run12', exist_ok=True)
        if ("MEAN" in self.execution_mode) or ("FULL" in self.execution_mode):
            os.makedirs(self.work_dir+'/networks/network_mean', exist_ok=True)
        if ("SIGMA" in self.execution_mode) or ("FULL" in self.execution_mode):
            os.makedirs(self.work_dir+'/networks/network_sigma', exist_ok=True)
        if "FULL" in self.execution_mode:
            os.makedirs(self.work_dir+'/networks/network_full', exist_ok=True)
        if "ENSEMBLE" in self.execution_mode:
            for i in range(self.num_networks):
                os.makedirs(self.work_dir+'/networks/network_'+str(i), exist_ok=True)

        os.system(f'cp config.json {self.work_dir}/config.json')

    def get_work_dir(self):
        return self.work_dir
    
    def get_tree_dir(self):
        return self.tree_dir
    
    def get_period(self):
        return self.period
    
    def creat_job(self):
        excute_dir = self.CONF["directories"]["macro_dir"]+"/Training-Neural-Networks"
        os.system(f'cp {excute_dir}/{self.CONF["network"]["training_file"]}  {self.work_dir}/train.py -f')
        os.system(f'cp {excute_dir}/{self.CONF["network"]["configurations_file"]} {self.work_dir} -f')
        print("Job created successfully!\n")    
    
if __name__ == '__main__':
    
    configs_file = open("/home/mingze/work/pid_calib/my_nn_work/Training-Neural-Networks/config.json", "r")

    path = "/home/mingze/work/pid_calib/my_nn_work/input"
    dir_ops = DirOps(path, configs_file)
    dir_ops.read_file()
    dir_ops.make_dir()
    dir_ops.creat_job()
