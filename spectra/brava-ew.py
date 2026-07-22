#!/usr/bin/env python3
import numpy as np
import glob
import os

import matplotlib
matplotlib.use("Qt5Agg")   # or "TkAgg"
import matplotlib.pyplot as plt

from numpy.linalg import inv
from matplotlib.widgets import LassoSelector
from matplotlib.path import Path
from scipy.optimize import curve_fit
from scipy.integrate import simpson
from astropy.io import ascii


x_line, y_line = [], []
x_bcon, y_bcon = [], []
x_rcon, y_rcon = [], []


c_s = 299792.458 #kms-1


class SelectFromCollection:


    def __init__(self, ax, collection, alpha_other=0.3):
        self.canvas = ax.figure.canvas
        self.collection = collection
        self.alpha_other = alpha_other

        self.xys = collection.get_offsets()
        self.Npts = len(self.xys)

        self.fc = [[0.0, 0., 0.0, 1.0]]#[[1., 0., 0., 1.]]
        if len(self.fc) == 0:
            raise ValueError('Collection must have a facecolor')

        elif len(self.fc) == 1:
            self.fc = np.tile(self.fc, (self.Npts, 1))

        self.lasso = LassoSelector(ax, onselect=self.onselect)
        self.ind = []


    def onselect(self, verts):
        path = Path(verts)
        self.ind = np.nonzero(path.contains_points(self.xys))[0]
        self.fc[:, -1] = self.alpha_other
        self.fc[self.ind, -1] = 1
        self.collection.set_facecolors(self.fc) #
        self.canvas.draw_idle()


    def disconnect(self):
        self.lasso.disconnect_events()
        self.fc[:, -1] = 1
        self.collection.set_facecolors(self.fc)
        self.canvas.draw_idle()



def accept(event):

    global x_line, y_line, x_bcon, y_bcon, x_rcon, y_rcon

    if event.key == "l":
        x_line, y_line = [], []
        print(" --------------------------- ")
        print(" ------ Line selected ------ ")
        print(" --------------------------- ")
        x_line += selector.xys[selector.ind][:,0].tolist()
        y_line += selector.xys[selector.ind][:,1].tolist()
        

    elif event.key == "b":
        x_bcon, y_bcon = [], []
        print(" --------------------------- ")
        print(" --- Cont blue selected ---- ")
        print(" --------------------------- ")
        x_bcon += selector.xys[selector.ind][:,0].tolist()
        y_bcon += selector.xys[selector.ind][:,1].tolist()
        

    elif event.key == "r":
        x_rcon, y_rcon = [], []
        print(" --------------------------- ")
        print(" ---- Cont red selected ---- ")
        print(" --------------------------- ")
        x_rcon += selector.xys[selector.ind][:,0].tolist()
        y_rcon += selector.xys[selector.ind][:,1].tolist()

    else:
        pass



def find_conti(spec, w_step):

    left, right = [], []

    for i in range(len(spec)-1):
        if i == 0:
            left.append(spec[i])

        if abs(spec[i+1] - spec[i]) < w_step*1.5:
            continue

        else:
            right.append(spec[i])
            if i < len(spec): left.append(spec[i+1])

    right.append(spec[i])

    return np.array(left), np.array(right)



def lsq_fit(x, y, yerr=[], degree=2):
    """Implementation of the least squares method.

    Parameters
    ----------
    x : 'array_like, shape (N, )'
        Timebase, usually heliocentric Julian date 
    y : 'array_like, shape (N, )'
        Magnitudes of a given star
    yerr : 'array_like, shape (N, )'
        Uncertainties on given magnitudes
    degree : 'int'
        Degree of the fit (either polynomial or Fourier series)

    Returns:
    ------- 
    b : 'array_like, shape (G, )'
        Coefficitients of the fit
    eb : 'array_like, shape (G, )'
        Uncertainties on the coefficitients
    sigma : 'float'
        Sigma of the fit
    chi_u : 'float'
        Reduced chi square of the fit
    H : 'array_like, shape (N, G)'
        Covariance matrix of the fit
        
    """ 

    if len(yerr) == 0: W = np.diag(np.ones(len(x)))
    else: W = np.diag(yerr)


    X = np.vstack([x**(degree-i) for i in range(degree+1)]).T

    V = X.T @ W @ X
    U = X.T @ W @ y

    try: H = inv(V) # Covariance matrix (must be positively definite)

    except np.linalg.LinAlgError: 
        print ("Got one: LinAlgError!")
        return np.zeros(len(X)), np.zeros(len(X)), 0.0, 0.0, np.zeros(len(X))    

    b = inv(V) @ U # Fit coefficients
        
    y_p = X @ b 
    
    chi = y.T @ W @ y - b.T @ U
            
    chi_u = chi / (len(y) - (np.shape(X)[1] + 1)) # Reduced chi_square
    sigma = np.sqrt(chi/ (len(y) - (np.shape(X)[1] + 1))) # Sigma of the fit
    eb = np.sqrt(chi_u*np.diag(H)) # Uncertainty of fit coefficients

    return b, eb, sigma, chi_u, H


def select_continuum(left, right, x):
    
    j = 0
    slicer = []
    for i in range(len(x)):
        if x[i] < left[j]:
            continue

        elif left[j] < x[i] < right[j]:
            slicer.append(i)

        elif x[i] > right[j]:
            j += 1
            if j == len(left): break
                
    return slicer


def gaussA(x, A, mu, ss):
    return A*np.exp(-(x-mu)**2/2/ss**2)


##########################################################################################
############################### HERE I LOAD THE CONTINUUM ################################
##########################################################################################

conti_regions = np.genfromtxt("continuum.region", dtype=float)
left_all, right_all = conti_regions[:,0], conti_regions[:,1]

slicer_template = np.where( (right_all > 846.9) & (left_all < 852.5) )
left, right = left_all[slicer_template]*10., right_all[slicer_template]*10.


##############################################################################
########################### Here I load the data for all stars ###############
##############################################################################


path_folders = glob.glob("*.csv")
print(path_folders)
namess = []
for i in range(len(path_folders)):
    #only using 6 here because I know the length of my files. this is not optimal
    namess.append(str(path_folders[i])[:-4])
print(namess)

##############################################################################
############################### SETING-UP FILES FOR WRITING ##################
##############################################################################

if os.path.exists("EW-Ca8498.file"):
    new_ew = open("EW-Ca8498.file", "a")

    if os.path.getsize("EW-Ca8498.file") == 0:
        list_of_names = np.array([], dtype=str)

    else:
        data = np.genfromtxt("EW-Ca8498.file", dtype=str)

        if data.ndim == 1:
            list_of_names = np.array([data[0]])
        else:
            list_of_names = data[:, 0]

else:
    new_ew = open("EW-Ca8498.file", "w")
    list_of_names = np.array([], dtype=str)


 ##########################################################################################
##########################################################################################
##########################################################################################
print("N spectra:", len(path_folders))
print("N names:", len(namess))
for i, (pat_nam, nam) in enumerate(zip(path_folders, namess)):

    plt.rcParams.update({'font.size': 20})
    print(list_of_names)
    #if nam not in list_of_names:
    if nam not in list_of_names:
        print(pat_nam)

        data_spectra = np.genfromtxt(pat_nam, delimiter=',', skip_header=1)
        #data_spectra = np.genfromtxt(pat_nam) 
        wave_all, flux_all = data_spectra[:,0], data_spectra[:,1]

        # Cutting out the important line
        slice_calc = np.where(( 8469. < wave_all ) & ( wave_all < 8540. ))
        wave, flux = wave_all[slice_calc], flux_all[slice_calc]
        w_step = wave[1] - wave[0]
     
        # Break setup
        reply, reply_closure = "", ""


        ew = [0.,0.,0.,]

        while (reply != "end"):


            ######################################
            # FIRST SELECT CONTINUUM AND LINE(S) #
            ######################################

            fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(10,7))
            snr_inverse = 0.0

            # Marks continuum
            ax.axhline(1., c="green")

            # Marks lines-initialy
            ax.axvspan(8497.2, 8498.8, facecolor="r", alpha=0.15)


            # Display where continuum is based on synthesis
            for j in range(len(left)):
                ax.axvspan(left[j], right[j], facecolor="g", alpha=0.15)

                    
            # Initial phase, where I have not marked contiinum, only the one from synthesis is used
            if (len(x_bcon) == 0) or (len(x_rcon) == 0):


                # Normalize the flux
                slicer_conti = select_continuum(left, right, wave)
                b, eb, sigma, chi_u, H = lsq_fit(wave[slicer_conti], flux[slicer_conti], degree=1)
                conti_flux = 1. + (flux - np.polyval(b, wave)) / np.polyval(b, wave)


                # Check the SN ratio at continuum
                snr_inverse = np.std(conti_flux[slicer_conti])
                ax.set_ylim(0.0, 1.5)


            # Here I set the new continuum if it is necessary (it is ..)
            else: 

                # Conecting both blue and red sides of the spectrum
                x_cont = x_bcon + x_rcon
                y_cont = y_bcon + y_rcon

                lef, rig = find_conti(x_cont, w_step)

                # Display where the new continuum is
                for j in range(len(lef)):
                    plt.axvspan(lef[j], rig[j], facecolor="g", alpha=0.15)


                # Normalize the flux
                slicer_conti = select_continuum(lef, rig, wave)
                b, eb, sigma, chi_u, H = lsq_fit(wave[slicer_conti], flux[slicer_conti], degree=1)
                conti_flux = 1. + (flux - np.polyval(b, wave)) / np.polyval(b, wave)

                # Check the SN ratio at continuum
                snr_inverse = np.std(conti_flux[slicer_conti])
                ax.set_ylim(0.0, 1.5)

            # After selecting line and fiting it
            if len(x_line) > 0:

                # Selecting just line
                just_line = np.where((wave >= min(x_line)) & (wave <= max(x_line)))
                        
                # Generating the "x" for the fit
                wave_fit = np.linspace(min(wave), max(wave), 10000)

                # Preparation and fiting of the line
                flip_conti = -1.*conti_flux + 1.
                x0 = [abs(max(conti_flux) - min(conti_flux)), np.median(x_line), 1.]
                popt_gauss, pcov_gauss = curve_fit(gaussA, wave[just_line], flip_conti[just_line], 
                    p0=x0, absolute_sigma=True, sigma=np.ones(len(wave[just_line]))*snr_inverse)


                # Estimating errors of the equivalent width using regular Monte Carlo err sim
                # based on covariance matrix of the fit coeff
                # perr = np.sqrt(np.diag(pcov_gauss))
                popt_mc = np.random.multivariate_normal(popt_gauss, [cov for cov in pcov_gauss], 1000)
                ew = np.array( [simpson(gaussA(wave_fit, *ppp), dx=abs(wave_fit[0]-wave_fit[1])) for ppp in popt_mc] )
                # print(ew)
                print('ew gotten')

                # Plotting the distribution of fits based on varying the points in the line.
                ax.axvspan(min(x_line), max(x_line), facecolor="r", alpha=0.15)
                for ppp in range(0, len(popt_mc),10):
                    ax.plot(wave_fit, -1.*gaussA(wave_fit, *popt_mc[ppp]) + 1., alpha=0.15, 
                        lw=0.6, c="C0", rasterized=True, zorder=-20)


                # Selecting the EW of the line and showing the fit quality
                ax.axvline(popt_gauss[1]-np.average(ew)/2., c="k", lw=0.75, ls="--")
                ax.axvline(popt_gauss[1]+np.average(ew)/2., c="k", lw=0.75, ls="--")
                ax.plot(wave_fit, -1.*gaussA(wave_fit, *popt_gauss) + 1., c="C3", rasterized=True)



            ax.plot(wave, conti_flux, c="k", zorder=-10, alpha=0.25)
            ax.errorbar(wave, conti_flux, yerr=snr_inverse, fmt=".", color="k", ms=0.5, alpha=0.5, lw=0.5, zorder=-10)
            pts = ax.scatter(wave, conti_flux, s=50, marker=".", c="k", zorder=-10)


            selector = SelectFromCollection(ax, pts)
            fig.canvas.mpl_connect("key_press_event", accept)
            ax.set_ylim(0.0, 1.5)
            ax.set_xlim(min(wave)-10., max(wave)+10.)
            plt.xlabel(r'Wavelength $\AA$')
            plt.ylabel('Normalized Flux')
            # te = "OGLE_35459" if nam=="norm_1" else "OGLE-35315"
            # print(te)
            # plt.text(0.8,0.82,te,transform=plt.gca().transAxes)
            plt.show()
            print("About to plot:", pat_nam)

            reply = input("Work on the line and continuum again?: ")

            if reply == "bad":
                ew, snr_inverse = np.ones(1000)*-99., -99
                break
            ##########################################################################################
            ######################################## FINISHED ########################################
            ##########################################################################################

        
        x_line, y_line = [], []
        x_bcon, y_bcon = [], []
        x_rcon, y_rcon = [], []
        if len(ew) > 5:
            
            # Writting to a file
            radek = "%s %.5f %.5f %.3f %.3f\n" %(nam, np.average(ew)*1000., 
                np.std(ew)*1000, snr_inverse, 1/snr_inverse)

            new_ew.write(radek)


        reply_closure = input("Shall we call it a day?: ")
        if reply_closure == "yes":
            new_ew.close()
            break
