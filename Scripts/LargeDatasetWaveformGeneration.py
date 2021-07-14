### This code is intended to be run in parallel, with something like condor, in order to produce a collection of evenly sampled waveforms across multiple parameters. The PYCBC library will be used to construct these waveforms, with IMRPhenomXPHM. N will be the number of waveforms produced, and therefore the number of condor nodes?

#Imports
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

import pylab
import matplotlib as plt
plt.use('Agg')
import matplotlib.pyplot as pplt
import numpy as np
import pandas as pd
import math
import random
from copy import copy
import scipy as sp
from scipy.signal import get_window
from scipy.stats import truncnorm
import astropy.units as u
from astropy.cosmology import Planck13, z_at_value
from astropy.cosmology import FlatLambdaCDM

import bilby
import gwpy
from gwpy.timeseries import TimeSeries
from gwpy.frequencyseries import FrequencySeries
import pycbc.noise
import pycbc.psd
from pycbc.filter import match
from pycbc.filter import matched_filter
from pycbc.waveform import get_td_waveform
from pycbc.waveform import get_fd_waveform
from pycbc.detector import Detector
from pycbc.catalog import Merger
from pycbc.filter import resample_to_delta_t, highpass
from pycbc.psd import interpolate, inverse_spectrum_truncation
from gwosc.datasets import event_gps

#Randomized Parameter Arrays
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

N = 5 #this is the number of waveforms and condor jobs
   
#mass variables 
m1 = np.random.uniform(3, 300, N)
m2 = np.random.uniform(3, 300, N)
q = m1 + m2
ratio = (m1*m2)
chirp = q*(m1*m2/q)**(3/5)
sym_ratio = (m1*m2)/q**2
redu_mass = (q)/(m1*m2)

#spin variables #?

chi1 = truncnorm.rvs(0, 1, loc=0.2, size=N)
chi2 = truncnorm.rvs(0, 1, loc=0.2, size=N)

chi_theta1 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_theta2 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_alpha1 = truncnorm.rvs((0), (2*np.pi), loc=0.1, size=N)
chi_alpha2 = truncnorm.rvs((0), (2*np.pi), loc=0.1,size=N)

s1z= chi1 * np.sin(chi_theta1)
s1x= chi1 * np.cos(chi_alpha1)
s1y= chi1 * np.cos(chi_theta1)
s2z= chi2 * np.sin(chi_theta2)
s2x= chi2 * np.cos(chi_alpha2)
s2y= chi2 * np.cos(chi_theta2)

s = [s1z, s1x, s1y, s2z, s2x, s2y]
for i in range(6):
    dummy = s[i]
    for j in range(N):
        if dummy[j] > (1/(3**0.5)):
            dummy[j] = (1/(3**0.5)) - 0.00000001
        if dummy[j] < -(1/(3**0.5)):
            dummy[j] = (1/(3**0.5)) + 0.00000001

chi_eff = (chi1*np.cos(chi_theta1) + q*chi2*np.cos(chi_theta2)) / (1 + q)
chi_p = np.zeros(N)
for i in range(N):
	chi_p[i] = np.max([chi1[i]*np.sin(chi_theta1[i]), ((4*q[i] + 3)/(4 +3*q[i]))*q[i]*chi2[i]*np.sin(chi_theta2[i])])
    
#orientation/location variables
dl = np.random.uniform(100, 10000, N) #in Mpc
z = np.zeros(N)
for i in range(N):
    z[i] += z_at_value(Planck13.luminosity_distance, dl[i]* u.Mpc, zmin= 0.01, zmax = 1.5)

inc = np.random.uniform(-0.5*np.pi, 0.5*np.pi, N) #theta of orbital plane # only pi radians, right?
azi = np.random.uniform(0, 2*np.pi, N)

#observation variables
ra = np.random.uniform(0, 2*np.pi, N)
dec = np.random.uniform(-0.5*np.pi, 0.5*np.pi, N)


#For Loops 4 life
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#define some arrays/ constant variables
modes = [[2,2], [3,2], [3,3], [4,4]]

'''H1 = bilby.gw.detector.get_empty_interferometer("H1")
det_h1 = Detector('H1')
signal_h1 = det_h1.project_wave(hp, hc,  right_ascension, declination, polarization)'''


nets = range(2) #[O3, O4, O5, CE] #? # still unsure of how to implement this before the waveform
delta_t = 1/4096 # inverse sampling rate
flow = 20 #Hz


for mode in modes:
	'''for higher order mode'''
        # Specify whether to comupte the waveforms with higher order modes
        #https://lscsoft.docs.ligo.org/lalsuite/lalsimulation/group___l_a_l_sim_i_m_r_phenom_x__c.html
        #possibly up to 22 modes
	print(mode)

	for network in nets:
		'''for detectors'''
                # Array of the detector networks that will be used
                # networks = [O3, O4, O5, CE]
                #real O3 data will not be used here? We will just compare/check at the end

		for redshift in z:
			'''for red shift'''
			# Red shift bins from ~0 to 1 (maybe higher)

			shift_mass1 = (1+redshift) *(ratio * q/m2)**0.5
			shift_mass2 = (1+redshift) *(ratio * q/m2)**0.5

			for rmass1, rmass2 in zip(shift_mass1, shift_mass2):
				'''for masses'''
        	                # Use the randomized masses and red shift them
	                        # The red shifted masses will be given to the waveform families to replicate what earth based detectors see
				'''make the waveform with random parameters'''
    				# Use all the parameters to create N waveforms in parameter space
				# Make SNRs to write into a hdf5 file

				for i in range(N):
					hp, hc = get_td_waveform(approximant= 'IMRPhenomXPHM',
								mass1 = rmass1,
								mass2 = rmass2,
								spin1z = s1z[i],
								spin1x = s1x[i],
								spin1y = s1y[i],
								spin2z = s2z[i],
								spin2x = s2x[i],
								spin2y = s2y[i],
								distance = dl[i],
								inclination = inc[i], 
								#long_asc_nodes = azi, #doesnt do anything here?
								delta_t = delta_t,
								f_lower = flow,
								mode_array = [mode])


#Saving the data?
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#hdf5 file??? To use for efficieny tables + FAR vs SNR + M1 vs M2
#use panda to make a csv file

networks= ['O3', 'O4']
redshifts = np.linspace(0, 1, 3)
q = np.linspace((1/8), 1, 3)
AETHER = (len(modes)*len(networks)*len(redshifts)*len(q))
hp = np.random.randn(4, AETHER)


temp = pd.MultiIndex.from_product([modes, nets, z, q])
haha_imagine = pd.DataFrame(hp, columns=temp)
haha_imagine_t = haha_imagine.T
haha_imagine_t

print (df)

