import sys
import os

sys.path.append("./Neural-Network-Class/NeuralNetworkClasses")

from tqdm import tqdm
from extract_from_root import *
from NN_class import *

import numpy as np
import scipy as sc
import pandas as pd
import matplotlib.pyplot as plt
import itertools
import onnxruntime as ort
import json

from scipy.optimize import curve_fit

import torch
import torch.nn as nn
from torch.utils.data import Dataset
from torch.utils.data import DataLoader
from torch.utils.data import Subset
import torch.nn.functional as F
import torch.optim as optim

from sklearn.model_selection import train_test_split
from sklearn import preprocessing
from sklearn.decomposition import PCA
from sklearn.pipeline import Pipeline

import matplotlib

from matplotlib import cm
import matplotlib.colors as mcolors
from matplotlib.colors import ListedColormap

matplotlib.rcParams['figure.figsize'] = (16, 9)

plt.rcParams.update({'text.latex.preamble' : r'\usepackage{amsmath}'})

jet_map = cm.jet(np.arange(cm.jet.N))
# Set alpha
jet_map[:,-1] = np.linspace(0, 1, cm.jet.N)
jet_map_alpha = ListedColormap(jet_map)

fontsize_axislabels = 17
momentum = np.logspace(-2,3,1000)

configs_file = os.path.abspath("config.json")
print("config file: ", os.path.abspath("config.json"), "\n")
config = json.load(open(configs_file, "r"))

input_file_name = config["directories"]["root_file"]
period, apass = input_file_name.split('_')[-2], input_file_name[:-5].split('_')[-1]

# data_path = "/data2/meiyi/data/SkimmedTree_UpdatednSigmaAndExpdEdx_Single_LHC24ao_apass1.root"
data_path = f"/data2/mili/tpc_work/training-output/{period}/{apass}/training_data/training_data.root"
#data_path = f"/data2/mili/tpc_work/training-output/grid2/{period}/{apass}/training_data/training_data.root"

#################################
cload = load_tree()
cload.print_trees(data_path)
LABELS_X = ['fTPCInnerParam', 'fTgl', 'fSigned1Pt', 'fMass', 'fNormMultTPC', 'fNormNClustersTPC']
LABELS_Y = ['fTPCSignal', 'fInvDeDxExpTPC']
data = cload.load(use_vars=[*LABELS_Y, *LABELS_X], path=data_path, load_latest=True, verbose=True)
labels = np.array(data[0])
fit_data = data[1]
#################################
reorder_index = []
for lab in [*LABELS_Y, *LABELS_X]:
    reorder_index.append(np.where(labels==lab)[0][0])
reorder_index = np.array(reorder_index)
fit_data = fit_data[:,reorder_index]
labels = labels[reorder_index]
#################################
mask_X = []
mask_y = []
for l in labels:
    mask_X.append(l in LABELS_X)
    mask_y.append(l in LABELS_Y)
X = fit_data[:,mask_X]
y = (fit_data[:,mask_y].T[0].flatten()*fit_data[:,mask_y].T[1].flatten())
#################################
network_path = f"/data2/mili/tpc_work/training-output/{period}/{apass}"
#network_path = f"/data2/mili/tpc_work/training-output/grid2/{period}/{apass}"

ort_sess_mean = ort.InferenceSession(network_path+"/networks/network_mean/net_onnx_mean.onnx")
ort_sess_sigma = ort.InferenceSession(network_path+"/networks/network_sigma/net_onnx_sigma.onnx")
ort_sess_full = ort.InferenceSession(network_path+"/networks/network_full/net_onnx_full.onnx")
##################################
def network(data, ort_session=ort_sess_full):
    return np.array(ort_session.run(None, {'input': (torch.tensor(data).float()).numpy()}))
##################################
plt.hist(network(X,ort_session=ort_sess_mean).flatten() - network(X,ort_session=ort_sess_full).T[0].flatten(), bins=1000, range=(-0.1,0.1))
plt.savefig(f"{network_path}/plot/mean_diff.pdf")
plt.close()
#################################
pars_list = ['fTPCInnerParam', 'fTgl', 'fSigned1Pt',  'fNormMultTPC', 'fNormNClustersTPC']
fitted_particles = ['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons']
mass_list = np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))
print(f"Mass list in file: {mass_list}")
for mass, particle in zip(mass_list,fitted_particles):
    mask_particle = fit_data[:,labels == "fMass"].flatten() == mass
    plt.figure(figsize=(100, 100))
    for ipar,par in enumerate(pars_list):
       
        net_x = X[mask_particle]
        par_mask = labels == par
        par_values = fit_data[mask_particle][:,par_mask].flatten()
        par_min = np.min(par_values)
        par_max = np.max(par_values)

        print(f"Particle: {particle}, Mass: {mass}, Parameter: {par}, Min: {par_min}, Max: {par_max}")

        plt.subplot(2, 3, ipar+1)
        plt.hist(par_values, bins=100, range=(par_min, par_max), alpha=0.5, label=f"{particle} {par}")
        plt.xlabel(par)
        plt.ylabel("Counts")
        plt.title(f"Distribution of {par} for {particle} with mass {mass}")
    plt.savefig(f"{network_path}/plot/{particle}_distributions.png")
    plt.close()
#################################       
par_list = ['fTPCInnerParam', 'fTgl', 'fSigned1Pt',  'fNormMultTPC', 'fNormNClustersTPC']
range_list = [[[-1.,1.],[-1,1.],[-1,0.],[-1.,1.],[-1.,1.],[-1.,1.]],
              [[-1.,1.],[-1,1.],[-1,1.],[-1.,1.],[-1.,1.],[-1.,1.]],
              [[-9.,9.],[-8,8.],[-5,5.],[-4.,4.],[-2.,2.],[-2.,2.]], 
              [[-3.,-1],[-3,-1],[-3,-1],[-3.,-1],[-3.,-1],[-3.,-1]],
              [[0.,0.05],[0.,0.05],[0.,0.05],[0.,0.05],[0.,0.05],[0.,0.05]]
            ]

sigma_range = [-3.,3.]
for plot_against,range_hists in zip(par_list,range_list):

    for i, mass in enumerate(np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))):
        
        if plot_against == 'fSigned1Pt' or plot_against == 'fTgl':
            x_space = np.linspace(range_hists[i][0], range_hists[i][1], 20*2)
        else:
            x_space = np.logspace(range_hists[i][0], range_hists[i][1], 20*2)
        y_space = np.linspace(sigma_range[0], sigma_range[1], 20*6)
        
        fitted_particles = ['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons']
        mask_pred = fit_data[:,labels=='fMass'].flatten() == mass

        net_x = X[mask_pred]
        net_out = network(net_x,ort_session=ort_sess_full)
        net_y = ((fit_data[:,labels=='fTPCSignal'].flatten()[mask_pred]*fit_data[:,labels=='fInvDeDxExpTPC'].flatten()[mask_pred] - net_out.T[0].flatten()))/(net_out.T[1].flatten()-net_out.T[0].flatten())
        # net_y = (net_out.T[0].flatten()-1)/(net_out.T[1].flatten()-net_out.T[0].flatten())
        pre_y =  (fit_data[:,labels=='fTPCSignal'].flatten()[mask_pred]*fit_data[:,labels=='fInvDeDxExpTPC'].flatten()[mask_pred]-1)/0.07

        plt.figure(figsize=(100, 100))
        pro_xbins = 25
        for ibin in range(pro_xbins):
        
            if plot_against == 'fSigned1Pt' or plot_against == 'fTgl':
                x_min = np.linspace(range_hists[i][0], range_hists[i][1], pro_xbins+1)[ibin]
                x_max = np.linspace(range_hists[i][0], range_hists[i][1], pro_xbins+1)[ibin+1]
            else:
                x_min = np.logspace(range_hists[i][0], range_hists[i][1], pro_xbins+1)[ibin]
                x_max = np.logspace(range_hists[i][0], range_hists[i][1], pro_xbins+1)[ibin+1]
        
            mask_bin = np.logical_and(fit_data[:,labels==plot_against].flatten()[mask_pred] >= x_min, fit_data[:,labels==plot_against].flatten()[mask_pred] < x_max)
        
            hist_net, xedges_net, yedges_net = np.histogram2d(fit_data[:,labels==plot_against].flatten()[mask_pred][mask_bin], net_y[mask_bin], bins=(x_space, y_space), range=[[-1.,1.],sigma_range])
            xedges_net = xedges_net[:-1]  # remove the last edge for xedges
            yedges_net = yedges_net[:-1]  # remove the last edge for yedges
            y_proj_net = np.sum(hist_net, axis=0)  # sum along the x-axis to get the projection on the y-axis
            y_proj_net = y_proj_net / np.sum(hist_net)  # normalize the projection

            hist_pre, xedges_pre, yedges_pre = np.histogram2d(fit_data[:,labels==plot_against].flatten()[mask_pred][mask_bin], pre_y[mask_bin], bins=(x_space, y_space), range=[[-1.,1.],sigma_range])
            xedges_pre = xedges_pre[:-1]
            yedges_pre = yedges_pre[:-1]
            y_proj_pre = np.sum(hist_pre, axis=0)
            y_proj_pre = y_proj_pre / np.sum(hist_pre)
            # y_proj_pre = y_proj_pre / np.sum(hist_pre)  # normalize the projection

        
            def gaussian(x, amp, mean, sigma):
                return amp * np.exp(-0.5 * ((x - mean) / sigma) ** 2)
            
            y_proj_net_range = y_proj_net[(yedges_net > sigma_range[0]) & (yedges_net < sigma_range[1])]
            yedges_net_range = yedges_net[(yedges_net > sigma_range[0]) & (yedges_net < sigma_range[1])]

            try:
                initial_guess = [np.max(y_proj_net_range), np.sum(y_proj_net_range * yedges_net_range) / np.sum(y_proj_net_range), np.std(yedges_net_range)]
                popt_net, _ = curve_fit(gaussian, yedges_net_range, y_proj_net_range, p0=initial_guess)
            except:
                print("Error: Curve fitting failed for net_y projection.")
                continue

            y_proj_net_fit = gaussian(yedges_net, *popt_net)

            y_proj_pre_range = y_proj_pre[(yedges_pre > sigma_range[0]) & (yedges_pre < sigma_range[1])]
            yedges_pre_range = yedges_pre[(yedges_pre > sigma_range[0]) & (yedges_pre < sigma_range[1])]

            try:
                initial_guess = [np.max(y_proj_pre_range), np.sum(y_proj_pre_range * yedges_pre_range) / np.sum(y_proj_pre_range), np.std(yedges_pre_range)]
                popt_pre, _ = curve_fit(gaussian, yedges_pre_range, y_proj_pre_range, p0=initial_guess)
            except:
                print("Error: Curve fitting failed for pre_y projection.")
                continue

            y_proj_pre_fit = gaussian(yedges_pre, *popt_pre)

            plt.subplot(5, 5, ibin+1)

            plt.plot(yedges_net, y_proj_net, label='Projected Histogram after network', color='blue')
            plt.plot(yedges_pre, y_proj_pre, label='Projected Histogram before network', color='red')
            plt.plot(yedges_net, y_proj_net_fit, label='Gaussian Fit after network', color='blue', linestyle='--')
            plt.plot(yedges_pre, y_proj_pre_fit, label='Gaussian Fit before network', color='red', linestyle='--')
            plt.fill_between(yedges_net, y_proj_net, alpha=0.5, color='blue')
            plt.fill_between(yedges_pre, y_proj_pre, alpha=0.5, color='red')
            plt.xlabel('y-axis value')
            plt.ylabel('Probability Density')
            plt.title(f'Projected Histogram for Bin {ibin+1}')

            plt.legend()
            plt.legend(loc='upper left', fontsize=12, title="Species: " + fitted_particles[i] + f"bin: {x_min:.2f}-{x_max:.2f}", title_fontsize=12)
            plt.axhline(0., c='black', label="0-line")
            plt.axvline(0., c='black', label="0-line")
        
            plt.text(0.58, 0.9, f'Net Fit: Mean={popt_net[1]:.2f}, Sigma={popt_net[2]:.2f}', transform=plt.gca().transAxes, fontsize=12, color='blue', fontweight='bold')
            plt.text(0.58, 0.8, f'Pre Fit: Mean={popt_pre[1]:.2f}, Sigma={popt_pre[2]:.2f}', transform=plt.gca().transAxes, fontsize=12, color='red', fontweight='bold')
            plt.xlabel(r'n[σ]', fontsize=fontsize_axislabels)
            plt.ylabel(r'$\frac{dE/dx_{TPC} - dE/dx_{exp}}{dE/dx_{TPC}}$ [σ]', fontsize=fontsize_axislabels)
            plt.xscale('linear')

        plt.tight_layout()
        plt.subplots_adjust(hspace=0.5)
        plt.savefig(f"{network_path}/plot/{plot_against}_projected_{fitted_particles[i]}.pdf", dpi=1000, bbox_inches='tight')
        plt.close()


        plt.hist2d(fit_data[:,labels==plot_against].flatten()[mask_pred], net_y, bins=(x_space, y_space), range=[range_hists[i],sigma_range], cmap=jet_map_alpha, norm=mcolors.LogNorm(), alpha=0.4)
        # plt.hist2d(fit_data[:,labels==plot_against].flatten()[mask_pred], pre_y, bins=(x_space, y_space), range=[range_hists[i],sigma_range], cmap=jet_map_alpha, norm=mcolors.LogNorm())
    
        plt.axhline(y=1,           # 直线所在的 y 值
            color='k',     # 颜色 (k = black)
            linestyle='--',# 线型 (实线 '-', 虚线 '--', 点线 ':', 等)
            linewidth=3) # 线宽

        # mean values for assigned species
        bins_sig_mean = 25
        mask_net_out = np.logical_and(net_y>sigma_range[0], net_y<sigma_range[1])
        mask_pre_out = np.logical_and(pre_y>sigma_range[0], pre_y<sigma_range[1])
        range_histograms = range_hists[i]

        if plot_against == 'fSigned1Pt' or plot_against == 'fTgl':
            net_bins = fit_data[:,labels==plot_against].flatten()[mask_pred][mask_net_out]
            pre_bins = fit_data[:,labels==plot_against].flatten()[mask_pred][mask_pre_out]
        else:        
            net_bins = np.log10(fit_data[:,labels==plot_against].flatten()[mask_pred])[mask_net_out]
            pre_bins = np.log10(fit_data[:,labels==plot_against].flatten()[mask_pred])[mask_pre_out]
        net_bins = np.where(np.isfinite(net_bins), net_bins, 0.000001)
        pre_bins = np.where(np.isfinite(pre_bins), pre_bins, 0.000001)
        
        net_binned_mean = sc.stats.binned_statistic(net_bins, net_y[mask_net_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        net_binned_sigma = sc.stats.binned_statistic(net_bins, net_y[mask_net_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        
        pre_binned_mean = sc.stats.binned_statistic(pre_bins, pre_y[mask_pre_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        pre_binned_sigma = sc.stats.binned_statistic(pre_bins, pre_y[mask_pre_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))



        bin_width_half = (range_histograms[1]-range_histograms[0])/(2*bins_sig_mean)
        if plot_against == 'fSigned1Pt' or plot_against == 'fTgl':
            bins = np.linspace(range_histograms[0], range_histograms[1], bins_sig_mean)
        else:
            bins = np.logspace(range_histograms[0], range_histograms[1], bins_sig_mean)

        
        plt.errorbar(bins, pre_binned_mean[0], yerr=pre_binned_sigma[0], xerr=0,
                                fmt='s', capsize=2., c='black', ls='--', elinewidth=3., label="Binned mean and sigma before network")
        
        plt.errorbar(bins, net_binned_mean[0], yerr=net_binned_sigma[0], xerr=0,
                                    fmt='o', capsize=2., c='red', ls='--', elinewidth=3., label="Binned mean and sigma after network")
        plt.xlabel(f'{plot_against}', fontsize=fontsize_axislabels)
        plt.ylabel(r'n[σ]', fontsize=fontsize_axislabels)
        if plot_against != 'fSigned1Pt' and plot_against != 'fTgl':
            plt.xscale('log')
        plt.ylim(sigma_range[0],sigma_range[1])
        plt.grid()
        plt.legend(title="Species: " + fitted_particles[i])
        plt.savefig(f"{network_path}/plot/{plot_against}_nsigma_{fitted_particles[i]}.pdf")
        plt.close()

import os
os.system(f"mkdir -p /home/common/TPCPID_calib/pp/{apass}/{period} && cp {network_path}/networks/network_full/net_onnx_full.onnx  /home/common/TPCPID_calib/pp/{apass}/{period}/net_onnx_full.onnx")
os.system(f"cp /home/mili/AliTPCPIDCalib/nohup.log  /{network_path}/running.log")
