"""
File: CreateDataset.py
Author: Mingze Li
Email: mingze.li@cern.ch
Date: 19/02/2025
version: 1.1.0
"""
import numpy as np
import scipy as sc
from .Formula import gauss
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from tqdm import tqdm
import scipy as sc
import json
import sys

class DataOps(object):

    def __init__(self, configs):
        self.configs_file = configs.name
        self.CONF = json.load(configs)

    def selector(self, X, Y, rangeX, rangeY, bins_sigma_mean = 200, p0 = [1.,0,0.1], use_gauss=False):

        X = np.log10(X)
        rangeX = np.log10(rangeX)
        
        binned_mean = sc.stats.binned_statistic(X, Y, statistic='mean', bins=bins_sigma_mean, range=(rangeX[0],rangeX[1]))
        binned_sigma = sc.stats.binned_statistic(X, Y, statistic='std', bins=bins_sigma_mean, range=(rangeX[0],rangeX[1]))

        bins = np.logspace(rangeX[0], rangeX[1], bins_sigma_mean+1)

        if use_gauss:
            for j in range(bins_sigma_mean):
                try:
                    hist1d = np.histogram(Y[(10**X>bins[j]) * (10**X<bins[j+1])], bins_sigma_mean, range=rangeY, density=False)
                    if isinstance(p0, str):
                        p0 = [1./(np.sqrt(2*np.pi)*binned_sigma[0][j]),binned_mean[0][j],binned_sigma[0][j]]
                    bin_centers = (hist1d[1][:-1] + hist1d[1][1:])/2
                    coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_centers, hist1d[0]/np.sum(hist1d[0]), p0=p0, bounds = ((-np.inf,-1.,0.),(np.inf,1.,np.inf)))
                    if((coeff[1] < 0.5) * (coeff[2] > -0.5) * (coeff[2] < 1.5) * (coeff[2] > 0.7)):
                        binned_mean[0][j], binned_sigma[0][j] = coeff[1], coeff[2]
                except Exception as e:
                    print(e)
                    continue

        x_ax = np.linspace(rangeX[0],rangeX[1], bins_sigma_mean)
        mask_poly = (x_ax>rangeX[0]) * (x_ax<rangeX[1])
        poly_mean = np.polyfit(x_ax[mask_poly],np.array(binned_mean[0])[mask_poly],deg=13)
        poly_sigma = np.polyfit(x_ax[mask_poly],(np.array(binned_mean[0])+np.array(binned_sigma[0]))[mask_poly],deg=13)

        return (np.abs((Y - np.polyval(poly_mean,X))/(np.polyval(poly_sigma,X) - np.polyval(poly_mean, X))) < 3.), poly_mean, poly_sigma, binned_mean, binned_sigma


    def get_training_data(self, cload, dir_ops):
    
        LABELS_X = self.CONF["labels_x"]
        LABELS_Y = self.CONF["labels_y"]
        debug_plot = self.CONF["pars"]["debug_plot"]
    
        mode = "full"
        import_labels = [*LABELS_Y, *LABELS_X, 'fPidIndex','fRunNumber']

        print("loading........")
        try:
            if mode=="full":
                labels, fit_data = cload.load(use_vars=import_labels, limit = 100, path=dir_ops.get_tree_dir(), load_latest=True, verbose=True)
                # Normalize fFT0Occ by a factor of 60000
                # ft0occ_index = np.where(labels == 'fFt0Occ')[0][0]  # Locate the index of fFT0Occ in labels
                # fit_data[:, ft0occ_index] /= 60000
            else:
                v0_labels, v0_data = cload.load(use_vars=import_labels, path=dir_ops.get_tree_dir(), limit = 10000000, key=b'O2tpctofv0Tree;21', load_latest=True, verbose=True)
                tpctof_labels, tpctof = cload.load(use_vars=import_labels, path=dir_ops.get_tree_dir(), limit = 10000000, key=b'O2tpctofv0Tree;20', load_latest=True, verbose=True)

                v0_data = v0_data[(v0_data[:,import_labels=="fMass"] < 0.13957030) * (v0_data[:,import_labels=="fMass"] > 0.13957045)] ### Excluding pions

                labels = np.array(v0_data[0])
                fit_data = v0_data[1]
                del v0_data

                # fit_data = np.vstack((fit_data, tpctof[1][tpctof[1][:,8]==3]))
                # fit_data = np.vstack((fit_data, tpctof[1][(tpctof[1][:,8]==4)*(tpctof[1][:,2]<0.8)]))
                fit_data = np.vstack((fit_data, tpctof[1]))
                del tpctof

            print("loaded")

        except Exception as e:
            print("Loading failed, error: ", e)
            sys.exit(1)

        if len(fit_data) >= 6e7:
            ### Downsampling at 100 mio. points...
            keep = 6e7/len(fit_data) # Keep that many percent of the original data: Here keeping 60 mio., aribtrary but reasonable
            mask_downsample = np.random.uniform(low=0.0, high=1.0, size=len(fit_data)) < keep
            fit_data = fit_data[mask_downsample]

        if debug_plot == True:
            fig = plt.figure(figsize=(16,9))
            x_space = np.logspace(-1., 1., 20*8)
            plt.hist2d(fit_data[:,labels=="fTPCInnerParam"].flatten(), fit_data[:,labels=="fTPCSignal"].flatten(), bins=(x_space, np.arange(1,200,0.1)), range=[[-1.,2.],[1.,200.]], cmap=cm.jet, norm=mcolors.LogNorm())
            plt.xscale("log")
            plt.grid()
            # plt.show()
            print(f"{dir_ops.get_work_dir()}/plot/TPCInnerParam_vs_TPCSignal.pdf")
            plt.savefig(f"{dir_ops.get_work_dir()}/plot/TPCInnerParam_vs_TPCSignal.pdf")
            plt.close()
            print("TPCInnerParam_vs_TPCSignal Plotted")

        reorder_index = []
        for lab in [*LABELS_Y, *LABELS_X, 'fPidIndex','fRunNumber']:
            reorder_index.append(np.where(labels==lab)[0][0])
        reorder_index = np.array(reorder_index)
        fit_data = fit_data[:,reorder_index]
        labels = labels[reorder_index]

        
        mass_idx = list(labels).index('fMass')
        mass_column = fit_data[:, mass_idx]  # shape = (N,)
        unique_masses, counts = np.unique(mass_column, return_counts=True)
        if  len(unique_masses) > 6 or min(unique_masses) < 0:
            print(f"Mass error, try to fix it but check manually!!")

        mass_values_to_keep = unique_masses[counts > 10000]
        target_mask = np.isin(mass_column, mass_values_to_keep)
        fit_data = fit_data[target_mask]

        mass_list = np.unique(fit_data.T[labels=='fMass'])
        print(f"Mass collected: {mass_list}")
        return fit_data, labels

    def sampling(self, new_data, fit_data, labels):
        ### Down- / Oversampling

        particles = self.CONF["particles"]   

        print("Data-points before: ", np.shape(new_data)[0])
        print(f"Mass list before sampling: {np.unique(new_data.T[labels=='fMass'])}")

        percentages = []
        for i, m in enumerate(np.sort(np.unique(new_data.T[labels=='fMass']))):
            percentages.append(np.sum(new_data.T[labels=='fMass'].flatten() == m)*100/np.shape(new_data)[0])
            
        desired_size = 6000000
        num_particles = np.shape(np.unique(fit_data.T[labels=='fMass']))[0]

        if len(np.unique(new_data.T[labels=='fMass']))==5:
            percentiles = [0.21,0.21,0.21,0.21,0.16]
        elif len(np.unique(new_data.T[labels=='fMass']))==4:
            percentiles = [0.25, 0.25, 0.25, 0.25]
        else:
            percentiles = [0.18,0.18,0.18,0.18,0.14,0.14]

        for i, m in enumerate(np.sort(np.unique(new_data.T[labels=='fMass']))):
            # if i==2:
            #     mask = (new_data.T[labels=='fMass'].flatten() == m)
            #     new_data = np.vstack((new_data,new_data[mask]))
            # if i==1:
            #     mask = (new_data.T[labels=='fMass'].flatten() == m)
            #     keep_others = (~mask).copy()
            #     mask = mask * (np.random.random(np.shape(mask))>0.2)
            #     new_data = new_data[keep_others+mask]
            
            mask = (new_data.T[labels=='fMass'].flatten() == m)
            
            ### Downsample
            if np.sum(mask)>desired_size*percentiles[i]:
                keep_others = (~mask).copy()
                mask = mask * (np.random.random(np.shape(mask)[0])<((desired_size*percentiles[i])/np.sum(mask)))
                new_data = new_data[keep_others+mask]
            ### Upsample
            else:
                randint = np.random.randint(0, np.sum(mask)-1, int(np.floor(desired_size*percentiles[i]-np.sum(mask))))
                new_data = np.vstack((new_data, new_data[mask][randint]))


        print("Data-points after: ", np.shape(new_data)[0], "\n")

        for i, m in enumerate(np.sort(np.unique(new_data.T[labels=='fMass']))):
            print(particles[i], ": ", np.sum(new_data.T[labels=='fMass'].flatten() == m)*100/np.shape(new_data)[0], "%")

        return new_data
    
    def sigma_selection(self, fit_data, labels, dir_ops):

        particles = self.CONF["particles"]
        debug_plot = self.CONF["pars"]["debug_plot"]
        # ## Training data selection
        # 
        # Here we perform the kinematic post-selections of the training data. Gaussian fits are performed and hard momentum cuts are applied

        # ### Kinematic selections

        # Initial 3 sigma selection
        new_data = fit_data
        full_mask = np.zeros(len(new_data))

        for i, m in enumerate(np.sort(np.unique(new_data.T[labels=='fMass']))):
            mask = (new_data.T[labels=='fMass'].flatten() == m)
            ratio_data = (new_data.T[labels=='fTPCSignal'].flatten()[mask]*new_data.T[labels=='fInvDeDxExpTPC'].flatten()[mask] - 1.)/0.07
            full_mask[mask] = np.abs(ratio_data)<3

        new_data = new_data[full_mask.astype(bool)]

        ### Excluding outside 3 sigma range for indiv. particle species

        momentum_ranges = {
            "Electrons": [np.log10(0.11),np.log10(12.)],
            "Pions": [np.log10(0.11),np.log10(20.)],
            "Kaons": [np.log10(0.12),np.log10(1.2)],
            "Protons": [np.log10(0.12),np.log10(15.)],
            "Deuterons": [np.log10(0.3),np.log10(2.)],
            "Tritons": [np.log10(0.3),np.log10(1.)]
        }

        momentum_ranges_array = np.array(list(momentum_ranges.values()))
        p_cut = 10**momentum_ranges_array

        rangeY = [-1.,1.]
        bins_sigma_mean = 200

        x_space = np.logspace(-1., 1.5, 20*8)
        y_space = np.linspace(-5, 5, 20*8)

        collect_data = 0

        print("collecting")

        for i, m in enumerate(np.sort(np.unique(new_data.T[labels=='fMass']))[:4]):
            
            print(f"Sigma selection for {particles[i]}: {m}")
            mask = (new_data.T[labels=='fMass'].flatten() == m)
            print(np.sum(mask))
            
            X = new_data[:,labels=="fTPCInnerParam"].flatten()[mask]
            Y = (new_data[:,labels=='fTPCSignal'].flatten()[mask]*new_data[:,labels=='fInvDeDxExpTPC'].flatten()[mask] - 1.)/0.07
            
            new_mask, poly_mean, poly_sigma, binned_mean, binned_sigma = self.selector(X, Y, 10**momentum_ranges_array[i], rangeY, bins_sigma_mean, p0 = "meansigma")
            
            test_data = new_data[mask]
                
            if i == 0:
                print("collecting 0")
                collect_data = test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]# + ((test_data[:,labels=='fTPCInnerParam'].flatten() >0.93) * (test_ratio > -1.2) * (test_ratio < 2.7))]        
            elif i == 1: 
                print("collecting 1")
                collect_data = np.vstack((collect_data, test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]))
            elif i == 2:
                print("collecting 2")
                # test_data = new_data[new_data.T[labels=='fMass'].flatten() == m]
                # test_ratio = (test_data[:,labels=='fTPCSignal'].flatten()*test_data[:,labels=='fInvDeDxExpTPC'].flatten() - 1)/0.05
                collect_data = np.vstack((collect_data, test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]))
            elif i == 3: 
                print("collecting 3")
                collect_data = np.vstack((collect_data, test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]))
            elif i == 4: 
                print("collecting 4")
                collect_data = np.vstack((collect_data, test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]))
            elif i == 5: 
                print("collecting 5")
                collect_data = np.vstack((collect_data, test_data[new_mask * (test_data[:,labels=='fTPCInnerParam'].flatten() > p_cut[i][0]) * (test_data[:,labels=='fTPCInnerParam'].flatten() < p_cut[i][1])]))
            else:
                print("This mass (" + str(m) + ") is not supported!")

            print("collected plotting")
            
            if debug_plot == True:
                fig = plt.figure(figsize=(16,9))
                plt.hist2d(X, Y, bins = (x_space, y_space), cmap=cm.jet, norm=mcolors.LogNorm())
                plt.colorbar()
                plt.errorbar(np.logspace(momentum_ranges_array[i][0], momentum_ranges_array[i][1], bins_sigma_mean), binned_mean[0], yerr=binned_sigma[0], xerr=0, fmt='.', capsize=2., c='black', ls='none', elinewidth=1.)
                plt.plot(10**np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000),np.polyval(poly_mean,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000)), linewidth=3., label='Poly. fit (deg = 13), mean')
                plt.plot(10**np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000),np.polyval(poly_sigma,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000)), linewidth=3.,  label='Poly. fit (deg = 13), sigma')
                plt.plot(10**np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000),
                        3*(np.polyval(poly_sigma,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000))-np.polyval(poly_mean,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000))) + np.polyval(poly_mean,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000)),
                        c="black", linewidth=3.,  label='Poly. fit (deg = 13), 3 sigma')
                plt.plot(10**np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000),
                        -3*(np.polyval(poly_sigma,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000))-np.polyval(poly_mean,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000))) + np.polyval(poly_mean,np.linspace(momentum_ranges_array[i][0],momentum_ranges_array[i][1], 1000)),
                        c="black", linewidth=3.,  label='Poly. fit (deg = 13), -3 sigma')

                plt.axvline(p_cut[i][0], c='black')         
                plt.axvline(p_cut[i][1], c='black')
                
                plt.xscale('log')
                plt.xlabel('p [GeV/c]')
                plt.ylabel('TPC Nσ, σ=7%')
                # plt.show()
                plt.savefig(f"{dir_ops.get_work_dir()}/plot/nSigma_{particles[i]}.pdf")
                plt.close()
                print(f"{particles[i]} NSigma plotted at:")
                print(dir_ops.get_work_dir())

        return collect_data
                
