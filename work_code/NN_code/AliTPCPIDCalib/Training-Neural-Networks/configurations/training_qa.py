"""
File: training_qa.py
Author: Christian Sonnabend
Email: christian.sonnabend@cern.ch
Date: 15/03/2024
"""

import sys
import os
import argparse
import onnxruntime as ort

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import ListedColormap, LogNorm

import scipy as sc

import json
import torch

parser = argparse.ArgumentParser()
parser.add_argument("-locdir", "--local-training-dir", default=".", help="Directory with the trained networks")
parser.add_argument("-outdir", "--output-dir", default=";", help="Directory for saving the QA output")
parser.add_argument("-data", "--data-file", default=";", help="Data-file on which to make QA") # Default value is placeholder
args = parser.parse_args()

### External json settings
configs_file = open("config.json", "r")
CONF = json.load(configs_file)

### execution settings
training_dir        = CONF["directories"]["training_dir"]

NN_dir = training_dir + "/../Neural-Network-Class/NeuralNetworkClasses"
sys.path.append(NN_dir)

from extract_from_root import load_tree

configs_file.close()


### Data preparation
def gauss(x, A, x0, sigma): 
    return A * np.exp(-(x - x0) ** 2 / (2 * sigma ** 2))
## Loading data and models

particles = ['Electrons', 'Muons', 'Pions', 'Kaons', 'Protons', 'Deuteron', 'Triton', r'Helium3']
masses = [0.000510998950, 0.1056583755, 0.13957039, 0.493677, 0.93827208816, 1.875613115, 2.8089211, 2.8083916]
charges = [1.,1.,1.,1.,1.,1.,1.,2.]
dict_particles_masses = dict(zip(particles, masses))

### Neural Network

if args.data_file == ";":
    data_path = args.local_training_dir + "/training_data.root"
else:
    data_path = args.data_file

if args.output_dir == ";":
    output_dir = args.local_training_dir+'/QA'
else:
    output_dir = args.output_dir

LABELS_X = ['fTPCInnerParam', 'fTgl', 'fSigned1Pt', 'fMass', 'fNormMultTPC', 'fNormNClustersTPC']
LABELS_Y = ['fTPCSignal', 'fInvDeDxExpTPC']

### General

jet_map = cm.jet(np.arange(cm.jet.N))
# Set alpha
jet_map[:,-1] = np.linspace(0, 1, cm.jet.N)
jet_map_alpha = ListedColormap(jet_map)

fontsize_axislabels = 17
momentum = np.logspace(-2,3,1000)
cload = load_tree()
data = cload.load(use_vars=None, path=data_path, load_latest=True, verbose=True)
labels = np.array(data[0])
fit_data = data[1]
del data

reorder_index = []
for lab in [*LABELS_Y, *LABELS_X]:
    reorder_index.append(np.where(labels==lab)[0][0])
reorder_index = np.array(reorder_index)
fit_data = fit_data[:,reorder_index]
labels = labels[reorder_index]
mask_X = []
mask_y = []
for l in labels:
    mask_X.append(l in LABELS_X)
    mask_y.append(l in LABELS_Y)

X = fit_data[:,mask_X]
y = (fit_data[:,mask_y].T[0].flatten()*fit_data[:,mask_y].T[1].flatten())

sess_options = ort.SessionOptions()
sess_options.execution_mode  = ort.ExecutionMode.ORT_PARALLEL
sess_options.intra_op_num_threads = 0
sess_options.inter_op_num_threads = 10
sess_options.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL

ort_sess_mean = ort.InferenceSession(args.local_training_dir+"/networks/network_mean/net_onnx_mean.onnx", sess_options)
ort_sess_sigma = ort.InferenceSession(args.local_training_dir+"/networks/network_sigma/net_onnx_sigma.onnx", sess_options)
ort_sess_full = ort.InferenceSession(args.local_training_dir+"/networks/network_full/net_onnx_full.onnx", sess_options)

def network(data, ort_session=ort_sess_full):
    return np.array(ort_session.run(None, {'input': (torch.tensor(data).float()).numpy()}))


def QA2D_NSigma_vs_Var(i, mass, plot_against = 'fTPCInnerParam', log_x = True, range_hists = [[-1.,1.]]*6, fitted_particles=['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons'], bins_sig_mean=100, sigma_range = [-3.,3.]):

    if i == 0:
        os.makedirs(output_dir + "/" + plot_against)

    print("Creating histograms for", fitted_particles[i], "against", plot_against)
    
    fig = plt.figure(figsize=(16,9))

    mask_pred = fit_data[:,labels=='fMass'].flatten() == mass
    if(np.sum(mask_pred)!=0):

        y_space = np.linspace(-3., 3., 20*6)
        net_x = X[mask_pred]
        # net_out = np.array([network(net_x,ort_session=ort_sess_mean).flatten(),network(net_x,ort_session=ort_sess_sigma).flatten()]).T
        # net_y = ((net_out.T[0].flatten()/(fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred])-1.)/(net_out.T[1].flatten())
        net_out = network(net_x,ort_session=ort_sess_full)
        net_y = (((fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred] - net_out.T[0].flatten()))/(net_out.T[1].flatten()-net_out.T[0].flatten())
        mask_net_out = np.logical_and(net_y>sigma_range[0], net_y<sigma_range[1])

        if log_x:
            x_space = np.logspace(range_hists[i][0], range_hists[i][1], 20*8)
            bins = np.logspace(range_hists[i][0], range_hists[i][1], bins_sig_mean+1)
            x_data = np.log10(fit_data[:,labels==plot_against].flatten()[mask_pred])[mask_net_out]
        else:
            x_space = np.linspace(range_hists[i][0], range_hists[i][1], 20*8)
            bins = np.linspace(range_hists[i][0], range_hists[i][1], bins_sig_mean+1)
            x_data = fit_data[:,labels==plot_against].flatten()[mask_pred][mask_net_out]

        plt.hist2d(fit_data[:,labels==plot_against].flatten()[mask_pred], net_y, bins=(x_space, y_space), range=[range_hists[i],[-3.,3.]], cmap=jet_map_alpha, norm=LogNorm())
        
        # mean values for assigned species

        binned_mean = sc.stats.binned_statistic(x_data, net_y[mask_net_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_hists[i][0],range_hists[i][1]))
        binned_sigma = sc.stats.binned_statistic(x_data, net_y[mask_net_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_hists[i][0],range_hists[i][1]))
        
        for j in range(bins_sig_mean):
            try:
                hist1d = np.histogram(net_y[(net_x.T[0]>bins[j]) * (net_x.T[0]<bins[j+1])], bins_sig_mean, range=(-3.,3.), density=False)
                bin_centers = (hist1d[1][:-1] + hist1d[1][1:])/2
                p0 = [30.,0.,1.]
                coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_centers, hist1d[0]/np.sum(hist1d[0]), p0=p0, bounds=([0.,-np.inf,0.],[np.inf,np.inf,np.inf]))
                binned_mean[0][j], binned_sigma[0][j] = coeff[1], coeff[2]
            except Exception as e:
                continue
        
        if log_x:
            plt.errorbar(10**np.linspace(range_hists[i][0],range_hists[i][1], bins_sig_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0,
                                    fmt='.', capsize=2., c='black', ls='none', elinewidth=1., label="Binned mean and sigma")
            plt.xscale('log')
        else:
            plt.errorbar(np.linspace(range_hists[i][0],range_hists[i][1], bins_sig_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0,
                                    fmt='.', capsize=2., c='black', ls='none', elinewidth=1., label="Binned mean and sigma")
        
        plt.xlabel(r'p [GeV/c]', fontsize=fontsize_axislabels)
        plt.ylabel(r'$\frac{dE/dx_{TPC} - dE/dx_{exp}}{dE/dx_{exp}}$ [σ]', fontsize=fontsize_axislabels)
        plt.ylim(-3.,3.)
        plt.grid()
        plt.colorbar(pad=0.01, aspect=25)
        plt.legend(title="Species: " + fitted_particles[i])
        plt.savefig(output_dir + "/" + plot_against + '/NetworkRatioNSigmaBins_' + fitted_particles[i] + "_" + plot_against + '.png', bbox_inches='tight', dpi=200)
        plt.show()

for i, mass in enumerate(np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))):
    QA2D_NSigma_vs_Var(i, mass, plot_against = 'fTPCInnerParam', log_x = True, range_hists = [[-1.,1.]]*6)
    QA2D_NSigma_vs_Var(i, mass, plot_against = 'fTgl', log_x = False, range_hists = [[-1.,1.]]*6)