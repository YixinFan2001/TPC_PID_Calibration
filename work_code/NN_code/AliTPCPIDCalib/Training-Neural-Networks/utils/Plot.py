import sys
import os

sys.path.append("/home/mili/AliTPCPIDCalib/Neural-Network-Class/NeuralNetworkClasses")

from tqdm import tqdm
from extract_from_root import *
from NN_class import *

import numpy as np
import scipy as sc
import pandas as pd
import matplotlib.pyplot as plt
import itertools
import onnxruntime as ort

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

def runQC(dir_ops):

    print("Plotting the Quality Check plots...")
    ### Bethe Bloch
    particles = ['Electrons', 'Muons', 'Pions', 'Kaons', 'Protons', 'Deuteron', 'Triton', r'Helium3']
    masses = [0.000510998950, 0.1056583755, 0.13957039, 0.493677, 0.93827208816, 1.875613115, 2.8089211, 2.8083916]
    charges = [1.,1.,1.,1.,1.,1.,1.,2.]

    ### Neural Network

    path = dir_ops.get_work_dir()
    plot_dir = path + "/plot/"
    network_path = path
    data_path = path + "/training_data/training_data.root"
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
    cload.print_trees(data_path)

    data = cload.load(use_vars=[*LABELS_Y, *LABELS_X], path=data_path, load_latest=True, verbose=True)
    labels = np.array(data[0])
    fit_data = data[1]
    del data

    print(np.shape(fit_data))
    print(labels)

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

    ort_sess_mean = ort.InferenceSession(network_path+"/networks/network_mean/net_onnx_mean.onnx")
    ort_sess_sigma = ort.InferenceSession(network_path+"/networks/network_sigma/net_onnx_sigma.onnx")
    ort_sess_full = ort.InferenceSession(network_path+"/networks/network_full/net_onnx_full.onnx")

    def network(data, ort_session=ort_sess_full):
        return np.array(ort_session.run(None, {'input': (torch.tensor(data).float()).numpy()}))
    
    plt.hist(network(X,ort_session=ort_sess_mean).flatten() - network(X,ort_session=ort_sess_full).T[0].flatten(), bins=1000, range=(-0.1,0.1))
    plt.savefig(plot_dir + "mean_diff.pdf")
    plt.close()
    range_hists = [[-1.,1.],[-1,1.],[-1,1.],[-1.,1.],[-1.,1.],[-1.,1.]]
    plot_against = 'fTPCInnerParam'

    for i, mass in enumerate(np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))):
        
        x_space = np.logspace(range_hists[i][0], range_hists[i][1], 20*8)
        y_space = np.linspace(-3., 3., 20*6)
        
        fitted_particles = ['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons']
        mask_pred = fit_data[:,labels=='fMass'].flatten() == mass

        net_x = X[mask_pred]
        # net_out = np.array([network(net_x,ort_session=ort_sess_mean).flatten(),network(net_x,ort_session=ort_sess_sigma).flatten()]).T
        # net_y = ((net_out.T[0].flatten()/(fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred])-1.)/(net_out.T[1].flatten())
        net_out = network(net_x,ort_session=ort_sess_full)
        net_y = (((fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred] - net_out.T[0].flatten()))/(net_out.T[1].flatten()-net_out.T[0].flatten())
        
        plt.hist2d(fit_data[:,labels==plot_against].flatten()[mask_pred], net_y, bins=(x_space, y_space), range=[[-1.,1.],[-3.,3.]], cmap=jet_map_alpha, norm=mcolors.LogNorm())
        
        # mean values for assigned species
        bins_sig_mean = 100
        sigma_range = [-3.,3.]
        mask_net_out = np.logical_and(net_y>sigma_range[0], net_y<sigma_range[1])
        range_histograms = [-1.,1.]

        binned_mean = sc.stats.binned_statistic(np.log10(fit_data[:,labels==plot_against].flatten()[mask_pred])[mask_net_out], net_y[mask_net_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        binned_sigma = sc.stats.binned_statistic(np.log10(fit_data[:,labels==plot_against].flatten()[mask_pred])[mask_net_out], net_y[mask_net_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        
        bin_width_half = (range_histograms[1]-range_histograms[0])/(2*bins_sig_mean)
        bins = np.logspace(range_histograms[0], range_histograms[1], bins_sig_mean+1)
        
        for j in range(bins_sig_mean):
            try:
                hist1d = np.histogram(net_y[(net_x.T[0]>bins[j]) * (net_x.T[0]<bins[j+1])], bins_sig_mean, range=(-3.,3.), density=False)
                bin_centers = (hist1d[1][:-1] + hist1d[1][1:])/2
                p0 = [30.,0.,1.]
                coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_centers, hist1d[0]/np.sum(hist1d[0]), p0=p0)
                binned_mean[0][j], binned_sigma[0][j] = coeff[1], coeff[2]
            except Exception as e:
                continue

        plt.errorbar(10**np.linspace(range_histograms[0],range_histograms[1],bins_sig_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0,
                                fmt='.', capsize=2., c='black', ls='none', elinewidth=1., label="Binned mean and sigma")
        

        #plt.axhline(0., c='black', label="0-line")
        plt.xlabel(r'p [GeV/c]', fontsize=fontsize_axislabels)
        #plt.ylabel(r'nσ: (data-BB)/data [#]')
        plt.ylabel(r'$\frac{dE/dx_{TPC} - dE/dx_{exp}}{dE/dx_{TPC}}$ [σ]', fontsize=fontsize_axislabels)
        plt.xscale('log')
        plt.ylim(-3.,3.)
        plt.grid()
        plt.colorbar(pad=0.01, aspect=25)
        plt.legend(title="Species: " + fitted_particles[i])
        #plt.savefig(saveplots_path + '/NetworkRatioNSigmaBinsSmallNet_' + fitted_particles[i] + '.png', bbox_inches='tight', dpi=200)
        plt.savefig(plot_dir + "NsigmaVSp_NN_{0}.pdf".format(fitted_particles[i]))
        plt.close()
        # for i, var in enumerate(net_x.T):
        #     plt.hist(var[((fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]>0.2) * (fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]<0.6) * (net_y>1.3) * (net_y<1.6)).flatten()], bins=200)
        #     plt.title(LABELS_X[i])
        #     plt.show()

    range_hists = [[-1.,1.]]*6
    plot_against = 'fTgl'

    for i, mass in enumerate(np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))):
        
        x_space = np.linspace(range_hists[i][0], range_hists[i][1], 20*8)
        y_space = np.linspace(-3., 3., 20*6)
        
        fitted_particles = ['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons']
        mask_pred = fit_data[:,labels=='fMass'].flatten() == mass

        net_x = X[mask_pred]
        # net_out = np.array([network(net_x,ort_session=ort_sess_mean).flatten(),network(net_x,ort_session=ort_sess_sigma).flatten()]).T
        # net_y = ((net_out.T[0].flatten()/(fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred])-1.)/(net_out.T[1].flatten())
        net_out = network(net_x,ort_session=ort_sess_full)
        net_y = (((fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred] - net_out.T[0].flatten()))/(net_out.T[1].flatten()-net_out.T[0].flatten())
        
        plt.hist2d(fit_data[:,labels==plot_against].flatten()[mask_pred], net_y, bins=(x_space, y_space), range=[[-1.,1.],[-3.,3.]], cmap=jet_map_alpha)
        
        # mean values for assigned species
        bins_sig_mean = 100
        sigma_range = [-3.,3.]
        mask_net_out = np.logical_and(net_y>sigma_range[0], net_y<sigma_range[1])
        range_histograms = [-1.,1.]

        binned_mean = sc.stats.binned_statistic(fit_data[:,labels==plot_against].flatten()[mask_pred][mask_net_out], net_y[mask_net_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        binned_sigma = sc.stats.binned_statistic(fit_data[:,labels==plot_against].flatten()[mask_pred][mask_net_out], net_y[mask_net_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        
        bin_width_half = (range_histograms[1]-range_histograms[0])/(2*bins_sig_mean)
        bins = np.linspace(range_histograms[0], range_histograms[1], bins_sig_mean+1)
        
        for j in range(bins_sig_mean):
            try:
                hist1d = np.histogram(net_y[(net_x.T[0]>bins[j]) * (net_x.T[0]<bins[j+1])], bins_sig_mean, range=(-3.,3.), density=False)
                bin_centers = (hist1d[1][:-1] + hist1d[1][1:])/2
                p0 = [30.,0.,1.]
                coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_centers, hist1d[0]/np.sum(hist1d[0]), p0=p0)
                binned_mean[0][j], binned_sigma[0][j] = coeff[1], coeff[2]
            except Exception as e:
                continue
        
        plt.errorbar(np.linspace(range_histograms[0],range_histograms[1], bins_sig_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0,
                                fmt='.', capsize=2., c='black', ls='none', elinewidth=1., label="Binned mean and sigma")
        

        #plt.axhline(0., c='black', label="0-line")
        plt.xlabel(r'tan(lambda)', fontsize=fontsize_axislabels)
        #plt.ylabel(r'nσ: (data-BB)/data [#]')
        plt.ylabel(r'$\frac{dE/dx_{TPC} - dE/dx_{exp}}{dE/dx_{TPC}}$ [σ]', fontsize=fontsize_axislabels)
        plt.ylim(-3.,3.)
        plt.grid()
        plt.colorbar(pad=0.01, aspect=25)
        plt.legend(title="Species: " + fitted_particles[i])
        #plt.savefig(saveplots_path + '/NetworkRatioNSigmaBinsSmallNet_' + fitted_particles[i] + '.png', bbox_inches='tight', dpi=200)
        plt.savefig(plot_dir + "NsigmaVSeta_NN_{0}.pdf".format(fitted_particles[i]))
        plt.close()
        # for i, var in enumerate(net_x.T):
        #     plt.hist(var[((fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]>0.2) * (fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]<0.6) * (net_y>1.3) * (net_y<1.6)).flatten()], bins=200)
        #     plt.title(LABELS_X[i])
        #     plt.show()

    range_hists = [[60.,152.]]*6
    plot_against = 'fNormNClustersTPC'

    for i, mass in enumerate(np.sort(np.unique(fit_data[:,labels=='fMass'].flatten()))):
        
        x_space = np.linspace(range_hists[i][0], range_hists[i][1], 92)
        y_space = np.linspace(-3., 3., 20*6)
        
        fitted_particles = ['Electrons', 'Pions', 'Kaons', 'Protons', 'Deuterons', 'Tritons']
        mask_pred = (fit_data[:,labels=='fMass'].flatten() == mass) * (np.abs(1./fit_data[:,labels=='fSigned1Pt'].flatten()) > 2.)

        net_x = X[mask_pred]
        # net_out = np.array([network(net_x,ort_session=ort_sess_mean).flatten(),network(net_x,ort_session=ort_sess_sigma).flatten()]).T
        # net_y = ((net_out.T[0].flatten()/(fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred])-1.)/(net_out.T[1].flatten())
        net_out = network(net_x,ort_session=ort_sess_full)
        net_y = (((fit_data[:,labels=='fTPCSignal'].flatten()*fit_data[:,labels=='fInvDeDxExpTPC'].flatten())[mask_pred] - net_out.T[0].flatten()))/(net_out.T[1].flatten()-net_out.T[0].flatten())
        
        plt.hist(((1./fit_data[:,labels==plot_against])**2*(152.)).flatten()[mask_pred], bins = (100),range = (60.,160.))
        plt.savefig(plot_dir + "NClu_dist_{0}.pdf".format(fitted_particles[i]))
        plt.close()

        plt.hist2d(((1./fit_data[:,labels==plot_against])**2*(152.)).flatten()[mask_pred], net_y, bins=(x_space, y_space), range=[[60.,152.],[-3.,3.]], cmap=jet_map_alpha)
        
        # mean values for assigned species
        bins_sig_mean = 92
        sigma_range = [-3.,3.]
        mask_net_out = np.logical_and(net_y>sigma_range[0], net_y<sigma_range[1])
        range_histograms = [60.5,152.5]

        binned_mean = sc.stats.binned_statistic(((1./fit_data[:,labels==plot_against])**2*(152.)).flatten()[mask_pred][mask_net_out], net_y[mask_net_out],
                                                statistic='mean', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        binned_sigma = sc.stats.binned_statistic(((1./fit_data[:,labels==plot_against])**2*(152.)).flatten()[mask_pred][mask_net_out], net_y[mask_net_out],
                                                statistic='std', bins=bins_sig_mean, range=(range_histograms[0],range_histograms[1]))
        
        bin_width_half = (range_histograms[1]-range_histograms[0])/(2*bins_sig_mean)
        bins = np.linspace(range_histograms[0], range_histograms[1], bins_sig_mean+1)
        
        for j in range(bins_sig_mean):
            try:
                hist1d = np.histogram(net_y[(net_x.T[0]>bins[j]) * (net_x.T[0]<bins[j+1])], bins_sig_mean, range=(-3.,3.), density=False)
                bin_centers = (hist1d[1][:-1] + hist1d[1][1:])/2
                p0 = [30.,0.,1.]
                coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_centers, hist1d[0]/np.sum(hist1d[0]), p0=p0)
                binned_mean[0][j], binned_sigma[0][j] = coeff[1], coeff[2]
            except Exception as e:
                continue
        
        plt.errorbar(np.linspace(range_histograms[0],range_histograms[1], bins_sig_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0,
                                fmt='.', capsize=2., c='black', ls='none', elinewidth=1., label="Binned mean and sigma")
        

        #plt.axhline(0., c='black', label="0-line")
        plt.xlabel(r'NCLs', fontsize=fontsize_axislabels)
        #plt.ylabel(r'nσ: (data-BB)/data [#]')
        plt.ylabel(r'$\frac{dE/dx_{TPC} - dE/dx_{exp}}{dE/dx_{TPC}}$ [σ]', fontsize=fontsize_axislabels)
        plt.ylim(-3.,3.)
        plt.grid()
        plt.colorbar(pad=0.01, aspect=25)
        plt.legend(title="Species: " + fitted_particles[i])
        #plt.savefig(saveplots_path + '/NetworkRatioNSigmaBinsSmallNet_' + fitted_particles[i] + '.png', bbox_inches='tight', dpi=200)
        plt.savefig(plot_dir + "NsigmaVSNcl_NN_{0}.pdf".format(fitted_particles[i]))
        plt.close()
        # for i, var in enumerate(net_x.T):
        #     plt.hist(var[((fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]>0.2) * (fit_data[:,labels=='fTPCInnerParam'].flatten()[mask_pred]<0.6) * (net_y>1.3) * (net_y<1.6)).flatten()], bins=200)
        #     plt.title(LABELS_X[i])
        #     plt.show()

    fig = plt.figure(figsize=(12,7.3))

    path_loss = network_path+'/networks/network_'
    type_loss = ['training', 'validation']
    title_loss = ['Training', 'Validation']
    colors_loss = ["cyan","orangered","violet","blue","red","purple"]

    for i, t_loss in enumerate(type_loss):
        for j, val in enumerate(["mean", "sigma", "full"]):
            loss = np.loadtxt(path_loss + val + '/' + t_loss + '_loss_' + val + '.txt')
            plt.plot(np.arange(len(loss)), loss, c=colors_loss[3*i+j], label=title_loss[i] + ' loss, ' + val)
    plt.xlabel(r'Epochs', fontsize=fontsize_axislabels)
    plt.ylabel(r'MSE loss', fontsize=fontsize_axislabels)
    plt.yscale('log')
    plt.grid()
    legend = plt.legend(title="Loss values")
    plt.setp(legend.get_title(), multialignment='center')
    plt.savefig(plot_dir + "loss.pdf")
    plt.close()
    xmin = np.array([1., -1., -10., 1., 0., 1.])
    xmax = np.array([100., 1., 10., 1., 0.5, 2.])

    ntracks = 10000000
    artificial_tracks = np.hstack((np.hstack((np.random.random((ntracks,3)), np.ones((ntracks,1))*0.13957039)), np.random.random((ntracks,2))))
    artificial_tracks = (xmax-xmin) * artificial_tracks + xmin  

    x_space = np.logspace(-1, 4, 40*8)
    y_space = np.linspace(0.5, 1.5, 20*6)
    plt.hist2d(artificial_tracks[:,0].flatten(), network(artificial_tracks,ort_session=ort_sess_full).T[0].flatten(), bins=(x_space, y_space), cmap=jet_map_alpha, norm=mcolors.LogNorm())
    plt.xscale('log')
    plt.xlabel(r'p [GeV/c]', fontsize=fontsize_axislabels)
    plt.colorbar()
    plt.grid()
    # plt.show()
    plt.savefig(plot_dir + "artificial_tracks.pdf")     
    plt.close()
    x_space = np.logspace(-1, 4, 40*8)
    y_space = np.linspace(0., .5, 20*6)
    plt.hist2d(artificial_tracks[:,0].flatten(), network(artificial_tracks,ort_session=ort_sess_full).T[1].flatten() - network(artificial_tracks,ort_session=ort_sess_full).T[0].flatten(), bins=(x_space, y_space), cmap=jet_map_alpha, norm=mcolors.LogNorm())
    plt.xscale('log')
    plt.xlabel(r'p [GeV/c]', fontsize=fontsize_axislabels)
    plt.colorbar()
    plt.grid()
    # plt.show()

    plt.savefig(plot_dir + "artificial_tracks_sigma.pdf")  
    plt.close()
    for i in range(6):
        plt.hist(artificial_tracks[network(artificial_tracks,ort_session=ort_sess_full).T[1].flatten() - network(artificial_tracks,ort_session=ort_sess_full).T[0].flatten() > 0.15][:,i], bins=100)
        plt.xlabel(LABELS_X[i], size=20)
        # plt.show()
        plt.savefig(plot_dir + "artificial_tracks_diff_{0}.pdf".format(LABELS_X[i]))
        plt.close()

