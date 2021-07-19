### This code is intended to be run in parallel, with something like condor, in order to produce a collection of evenly sampled waveforms across multiple parameters. The PYCBC library will be used to construct these waveforms, with IMRPhenomXPHM. N will be the number of waveforms produced, and therefore the number of condor nodes?

#Imports
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

import matplotlib as plt
plt.use('Agg')
import matplotlib.pyplot as pplt
import numpy as np
import pandas as pd
from gwpy.table import Table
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

from tqdm.auto import tqdm

#Randomized Parameter Arrays
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

N = 3 #this is the number of waveforms and condor jobs
   
#mass variables 
q = np.random.uniform(0.1, 1, N)

m1 = np.random.uniform(3, 300, N)
m2 = q*m1
mt = m1 + m2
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
            dummy[j] = (1/(3**0.5)) - 0.001
        if dummy[j] < -(1/(3**0.5)):
            dummy[j] = (1/(3**0.5)) + 0.001

'''chi_eff = (chi1*cos_theta1 + q*chi2*cos_theta2) / (1 + q)
chi_p = np.zeros(N)
for i in range(N):
	chi_p[i] = np.max([(chi1[i]*sin_theta1[i]), (((4*q[i] + 3)/(4 +3*q[i]))*q[i]*chi2[i]*sin_theta2[i])])'''
    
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

'''
H1 = bilby.gw.detector.get_empty_interferometer("H1")
det_h1 = Detector('H1')
L1 = bilby.gw.detector.get_empty_interferometer("L1")
det_l1 = Detector('L1')
V1 = bilby.gw.detector.get_empty_interferometer("V1")
det_v1 = Detector('V1')
GEO600 = bilby.gw.detector.get_empty_interferometer("GEO600")
det_geo600 = Detector('GEO600')
CE = bilby.gw.detector.get_empty_interferometer("CE")
det_ce = Detector('CE')'''

#For Loops 4 life
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#define some arrays/ constant variables

nets = ['O3', 'O4', 'CE'] #? # still unsure of how to implement this before the waveform
modes = [[2,2], [4,4]]
spins = [False, True]

delta_t = 1/4096 # inverse sampling rate
flow = 20 #Hz
tsamples = int(16 / delta_t)
delta_f = 1.0 / 16
flen = int(2048 / delta_f) + 1

psd = pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, flow)

#Initialize the Table
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

nets_f = ['bl', 'bh','fj']
modes_f = ['bl', 'bh','fj']
spins_f= [True, False,True]
s1 =  np.random.randn(3)
s2 = np.random.randn(3)
z_f= np.random.randn(3)
q_f = np.random.randn(3)
snr = np.random.randn(3)

my_table = Table(data = [nets_f, modes_f, spins_f, s1, s2, q_f, z_f, snr],
                names = ['network', 'modes', 'non-aligned spin', 's1', 's2', 'q','redshift', 'snr']
                )
print(my_table)
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

for network in nets:
	'''for detectors'''
	# Array of the detector networks that will be used
	print('loop' + str(network))

	for mode in modes:
		'''for higher order modes'''
	        # Specify whether to comupte the waveforms with higher order modes
        	#https://lscsoft.docs.ligo.org/lalsuite/lalsimulation/group___l_a_l_sim_i_m_r_phenom_x__c.html
		#print('modes')

		for spin in spins:
			'''for aligned spin vs precessing'''
			#Consider spin aligned (only z axis spin) vvs precessing waveforms
			print(spin)
			if spin==True:
                                p1x = s1x
                                p1y = s1y
                                p2x = s2x
                                p2y = s2y
			if spin==False:
				p1x = np.zeros(N)
				p1y = np.zeros(N)
				p2x = np.zeros(N)
				p2y = np.zeros(N)

			for mass1, mass2 in zip(m1, m2):
				'''for masses'''
        	                # Use the randomized masses and red shift them
	                        # The red shifted masses will be given to the waveform families to replicate what earth based detectors hear				
				#print('masses')
				q = mass2/mass1

				for redshift in z:
					'''for red shift'''
					# Red shift bins from 0 to 1 (maybe higher)
					
					rmass1 = (1+redshift) * mass1
					rmass2 = (1+redshift) * mass2
					#print('redshift')

					for i in range(N):
						'''Make some waves!'''
						# Will make N waveforms
						#print(rmass1, rmass2,s1z[i], s1x[i], s1y[i],s2z[i],s2x[i],s2y[i],dl[i],inc[i], mode)

						hp, hc = get_td_waveform(approximant= 'IMRPhenomXPHM',
									mass1 = rmass1,
									mass2 = rmass2,
									spin1z = s1z[i],
									spin1x = p1x[i],
									spin1y = p1y[i],
									spin2z = s2z[i],
									spin2x = p2x[i],
									spin2y = p2y[i],
									distance = dl[i],
									inclination = inc[i], 
									#long_asc_nodes = azi, #doesnt do anything here?
									delta_t = delta_t,
									f_lower = flow,
									mode_array = [mode])


						#snrrrrrr
						
						strain = pycbc.noise.noise_from_psd(tsamples, delta_t, psd, seed=127)
						stilde = strain.to_frequencyseries()
						hp = hp.to_frequencyseries(delta_f=stilde.delta_f)
						perfect = stilde + hp
						hp.resize(len(stilde))
						snr = pycbc.filter.matched_filter(hp, perfect, psd=psd, low_frequency_cutoff=flow)

						t1_spin = ((p1x[i]**2 + p1y[i]**2 +s1z[i]**2)**0.5)
						t2_spin = ((p2x[i]**2 + p2y[i]**2 +s2z[i]**2)**0.5)

						my_table.add_row([network, str(mode), spin, t1_spin, t2_spin, q, redshift, abs(max(snr))])

#						signal_h1 = det_h1.project_wave(hp, hc,  right_ascension, declination, polarization)
#						signal_l1 = det_l1.project_wave(hp, hc,  right_ascension, declination, polarization)
#						signal_v1 = det_v1.project_wave(hp, hc,  right_ascension, declination, polarization)
#						signal_geo600 = det_geo6001.project_wave(hp, hc,  right_ascension, declination, polarization)
#						signal_ce = det_ce1.project_wave(hp, hc,  right_ascension, declination, polarization)
				print(my_table)

#Saving the data?
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#hdf5 file??? To use for efficieny tables + FAR vs SNR + M1 vs M2
#use panda to make a csv file #or gwpy

print(my_table)
