import sys
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from tqdm import tqdm
import scipy as sc  

from .Formula import gauss

### Trending of MIP vs. runnumber

def MIP_Check(fit_data, labels):
    print("Processing trending of MIP pions vs. runnumber...")

    pions_at_mip = ((np.abs(fit_data[:, labels=="fTPCInnerParam"] - 0.4) < 0.01) * (np.abs(fit_data[:, labels=="fMass"] - 0.13957) < 0.0001)).flatten()
    run_numbers = np.sort(np.unique(fit_data[:, labels=="fRunNumber"]))
    gaussian_fits = list()
    for run in run_numbers:
        print("Run:", int(run))
        run_mask = (fit_data[:, labels=="fRunNumber"] == run).flatten() * pions_at_mip
        print("Number of MIP pions:", np.sum(run_mask))
        run_data = fit_data[run_mask]
        debug = 'This is for debugging:'
        for mult in tqdm(np.arange(0., 3., 0.1)):
            mask = (np.abs(run_data[:, labels=="fNormMultTPC"] - mult) < 0.1).flatten()
            sliced_data = run_data[mask]
            if np.sum(mask) < 1000:
                debug += f"\nMultiplicity: {mult}, Continue"
                continue
            hist = np.histogram(sliced_data[:,labels=="fTPCSignal"].flatten(), bins=100, density=True)
            bin_center = (hist[1][1:] + hist[1][:-1]) / 2
            p0 = [1./(np.sqrt(2*np.pi)*0.07*np.average(bin_center, weights=hist[0])),np.average(bin_center, weights=hist[0]),0.07*np.average(bin_center, weights=hist[0])]
            coeff, var_matrix = sc.optimize.curve_fit(gauss, bin_center, hist[0], p0=p0)
            gaussian_fits.append([run, mult, *coeff[1:], np.sum(mask)])
    gaussian_fits = np.array(gaussian_fits)

    print("Plotting MIP trending...\n")
    if len(gaussian_fits):
        mapper = dict()
        for i, run in enumerate(np.sort(np.unique(run_numbers))):
            mapper[run] = i
        index_x = list()
        for run in gaussian_fits[:,0]:
            index_x.append(mapper[run])

        fig, axs = plt.subplots(3, 1, sharex=True, figsize=(15, 15), gridspec_kw={'hspace': 0})

        scatter0 = axs[0].scatter(index_x, gaussian_fits[:,2], c=gaussian_fits[:,1], cmap="jet")
        cbar0 = fig.colorbar(scatter0, ax=axs[0])
        cbar0.set_label("norm. multiplicity", fontsize=18)
        cbar0.ax.tick_params(labelsize=15)
        axs[0].set_xlabel("runnumber", fontsize=18)
        axs[0].set_ylabel("dE/dx gaussian fit of MIP pions", fontsize=18)
        axs[0].grid()

        scatter1 = axs[1].scatter(index_x, gaussian_fits[:,2], c=gaussian_fits[:,3], cmap="hot")
        cbar1 = fig.colorbar(scatter1, ax=axs[1])
        cbar1.set_label("gaussian sigma", fontsize=18)
        cbar1.ax.tick_params(labelsize=15)
        axs[1].set_xlabel("runnumber", fontsize=18)
        axs[1].set_ylabel("dE/dx gaussian fit of MIP pions", fontsize=18)
        axs[1].grid()

        axs[2].set_xticks(np.arange(0, len(np.unique(gaussian_fits[:,0])), 1))
        axs[2].set_xticklabels(np.unique(gaussian_fits[:,0].astype(int)), rotation=90, fontsize=15)  # Set fontsize to 12
        scatter2 = axs[2].scatter(index_x, gaussian_fits[:,2], c=gaussian_fits[:,-1], cmap="inferno", norm=mcolors.LogNorm())
        cbar2 = fig.colorbar(scatter2, ax=axs[2])
        cbar2.set_label("#points in fit", fontsize=18)
        cbar2.ax.tick_params(labelsize=15)
        axs[2].set_xlabel("runnumber", fontsize=18)
        axs[2].set_ylabel("dE/dx gaussian fit of MIP pions", fontsize=18)
        axs[2].grid()

        return fig
    else:
        print("No data for MIP trending. Skipping...")

