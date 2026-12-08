#!/usr/bin/env python
# coding: utf-8
# Training_productData.py - 只产生training_data，不训练

import psutil
import os
import sys
from datetime import datetime

import numpy as np
import scipy as sc
from scipy import stats
import matplotlib.pyplot as plt
import random

from tqdm import tqdm

from matplotlib import cm
import matplotlib.colors as mcolors
import pandas as pd

import argparse
import json

from utils import DirOps, run_job, DataOps
from utils import MIP_Check, runQC

sys.path.append("../Neural-Network-Class/NeuralNetworkClasses")
from extract_from_root import load_tree

### Argument parser
parser = argparse.ArgumentParser()
parser.add_argument("-cfg", "--config", default="config.json", help="Path to the configuration file, default ./config.json")
args = parser.parse_args()

configs_file = os.path.abspath(args.config)
print("config file: ", os.path.abspath(args.config), "\n")
print(">>> 预处理模式：仅生成 training_data.root，不进行训练 <<<\n")

### Initialize the functional classes
dir_ops = DirOps(open(configs_file, "r"))
trainer = run_job(open(configs_file, "r"))
data_ops = DataOps(open(configs_file, "r"))
cload = load_tree()

### Create working directories
dir_ops.read_file()
dir_ops.make_dir()

### Load data from TTree
TTree = cload.print_trees(dir_ops.get_tree_dir())
print("\nLoading TTree:", dir_ops.get_tree_dir(), "\n")

### Reorganize the data for training
fit_data, labels = data_ops.get_training_data(cload, dir_ops)

### MIP trending
MIP_fig = MIP_Check(fit_data, labels)
MIP_fig.savefig(f"{dir_ops.get_work_dir()}/plot/MIP_Check.pdf")

### 3 Sigma selection
collect_data = data_ops.sigma_selection(fit_data, labels, dir_ops)

### Down/up Sampling
new_data = data_ops.sampling(collect_data, fit_data, labels)

### Export data to file
date = datetime.today().strftime('%d%m%Y')
cload.export_to_tree(f"{dir_ops.get_work_dir()}/Training_data/training_data.root", np.array(labels).astype(str), new_data, overwrite=True)

print("\n" + "=" * 60)
print("✓ 预处理完成！")
print(f"  training_data.root 已保存到:")
print(f"  {dir_ops.get_work_dir()}/Training_data/training_data.root")
print("=" * 60)
print("\n程序结束（仅生成训练数据，未进行训练）")
