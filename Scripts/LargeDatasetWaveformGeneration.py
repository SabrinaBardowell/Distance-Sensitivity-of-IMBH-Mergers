### This code is intended to be run in parallel, with something like condor, in order to produce a collection of evenly sampled waveforms across multiple parameters. The PYCBC library will be used to construct these waveforms, with IMRPhenomXPHM. N will be the number of waveforms produced, and therefore the number of condor nodes?

#Imports
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

import matplotlib as plt
plt.use('Agg')
import matplotlib.pyplot as pplt
import numpy as np
#import pandas as pd
from gwpy.table import Table
import math
import random
from copy import copy
import scipy as sp
from scipy.signal import get_window
from scipy.stats import truncnorm
import astropy
import astropy.units as u
from astropy.cosmology import Planck13, z_at_value
from astropy.cosmology import FlatLambdaCDM

#import bilby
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

#from tqdm.auto import tqdm

#Randomized Parameter Arrays
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

N = 3 #this is the number of waveforms and condor jobs
   
#mass variables 
q = np.random.uniform(0.1, 1, N)

m1 = np.random.uniform(10, 300, N)
m2 = q*m1
mt = m1 + m2
chirp = ((m1*m2)**(3/5))/((m1+m2)**(1/5))
sym_ratio = (m1*m2)/(m1+m2)**2
redu_mass = (m1*m2)/(m1+m2)

#spin variables #?

chi1 = truncnorm.rvs(0, 1, loc=0.2, size=N)
chi2 = truncnorm.rvs(0, 1, loc=0.2, size=N)

chi_theta1 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_theta2 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_alpha1 = truncnorm.rvs((0), (2*np.pi), loc=0.1, size=N)
chi_alpha2 = truncnorm.rvs((0), (2*np.pi), loc=0.1,size=N)

s1z= chi1 * np.cos(chi_theta1)
s1x= chi1 * np.sin(chi_theta1) * np.cos(chi_alpha1)
s1y= chi1 * np.sin(chi_theta1) * np.sin(chi_alpha1)
s2z= chi2 * np.cos(chi_theta2)
s2x= chi2 * np.sin(chi_theta2) * np.cos(chi_alpha2)
s2y= chi2 * np.cos(chi_theta2) * np.sin(chi_alpha2)

s = [s1z, s1x, s1y, s2z, s2x, s2y]
for i in range(6):
    dummy = s[i]
    for j in range(N):
        if dummy[j] > (1/(3**0.5)):
            dummy[j] = (1/(3**0.5)) - 0.001
        if dummy[j] < -(1/(3**0.5)):
            dummy[j] = (1/(3**0.5)) + 0.001


chi_eff = (chi1*np.cos(chi_theta1) + q*chi2*np.cos(chi_theta2)) / (1 + q)
chi_p = np.zeros(N)
for i in range(N):
	chi_p[i] = np.max([(chi1[i]*np.sin(chi_theta1[i])), (((4*q[i] + 3)/(4 +3*q[i]))*q[i]*chi2[i]*np.sin(chi_theta2[i]))])
    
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
phase = np.random.uniform(0, 2*np.pi, N)
time_coa = 0

# Detectors
H1 = Detector('H1')
L1 = Detector('L1')
V1 = Detector('V1')
K1 = Detector('K1')
X1 = Detector('X1')
LIO = Detector('I1')

#Function Writing?
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def total_strain(det, RA, DEC, POL, time, hp, hc):
	fp, fc = det.antenna_pattern(RA, DEC, POL, time)
	ht = fp * hp + fc * hc
	return ht

def det_snr(psd, hp, tsam, deltt, fl):
	strain = pycbc.noise.noise_from_psd(tsamples, delta_t, psd, seed=127)
	stilde = strain.to_frequencyseries()
	print(stilde.delta_f, hp.duration, stilde.duration)
	hp = hp.to_frequencyseries(delta_f=stilde.delta_f)
	perfect = stilde + hp
	hp.resize(len(stilde))
	snr = pycbc.filter.matched_filter(hp, perfect, psd=psd, low_frequency_cutoff=flow)
	return snr

#Constant Arrays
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

Lpsd = pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, flow) #THIS IS LIGO SPECIFIC, MAKE DIFF PSD FOR VIRGO, KAGRA, ECT
#https://pycbc.org/pycbc/latest/html/pycbc.psd.html?highlight=psds
Vpsd = pycbc.psd.AdvVirgo(flen, delta_f, flow)
Kpsd = pycbc.psd.KAGRA(flen, delta_f, flow)
#LIpsd = pycbc.psd.(flen, delta_f, flow)
Xpsd = pycbc.psd.CosmicExplorerP1600143(flen, delta_f, flow)

#Initialize the Table
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

nets_f = ['bl', 'bh','fj']
modes_f = ['bl', 'bh','fj']
spins_f= [True, False,True]
s1 =  np.random.randn(3)
s2 = np.random.randn(3)
z_f= np.random.randn(3)
q_f = np.random.randn(3)
m1_f = np.random.randn(3)
m2_f = np.random.randn(3)
snr = np.random.randn(3)
chirp_f = np.random.randn(3)
sym_ratio_f = np.random.randn(3)
redu_mass_f = np.random.randn(3)
chi_eff_f = np.random.randn(3)
chi_p_f = np.random.randn(3)

my_table = Table(data = [nets_f, modes_f, spins_f, s1, s2, q_f, m1_f, m2_f, z_f, snr, chirp_f, sym_ratio_f, redu_mass_f, chi_eff_f, chi_p_f],
                names = ['network', 'modes', 'non-aligned spin', 's1', 's2', 'q', 'm1', 'm2', 'redshift', 'optimal snr', 'chirp mass', 'symmetric mass ratio', 'reduced mass', 'chi effective', 'chi precessing']
                )
print(my_table)

#For Loops 4 Life
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

for network in nets:
	'''for detectors'''
	# Array of the detector networks that will be used
	print('loop' + str(network))
	'''if network = 'O3':
		net_snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2))**0.5
	elif network = 'O4':
		net_snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2))**0.5
	else network = 'CE':
		net_snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2)+(Xsnr**2))**0.5'''

	for mode in modes:
		'''for higher order modes'''
	        # Specify whether to comupte the waveforms with higher order modes
        	#https://lscsoft.docs.ligo.org/lalsuite/lalsimulation/group___l_a_l_sim_i_m_r_phenom_x__c.html
		#print('modes')

		for spin in spins:
			'''for aligned spin vs precessing'''
			#Consider spin aligned (only z axis spin) vs precessing waveforms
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

						print('spin'+ str(((p1x[i]**2 + p1y[i]**2 +s1z[i]**2)**0.5)), 'spin'+ str(((p2x[i]**2 + p2y[i]**2 +s2z[i]**2)**0.5)), 'masses'+str(mass1)+' ' + str(mass2))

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
									#inclination = inc[i], 
									#long_asc_nodes = azi, #doesnt do anything here?
									delta_t = delta_t,
									f_lower = flow,
									mode_array = [mode])

						Lh = total_strain(L1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						Hh = total_strain(H1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						Vh = total_strain(V1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						Kh = total_strain(K1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						LIh = total_strain(LIO, ra[i], dec[i], phase[i], time_coa, hp, hc)
						Xh = total_strain(X1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						
						#snrrrrrr

						Lsnr = det_snr(Lpsd, Lh, tsamples, delta_t, flow)
						Hsnr = det_snr(Lpsd, Hh, tsamples, delta_t, flow)
						Vsnr = det_snr(Vpsd, Vh, tsamples, delta_t, flow)
						Ksnr = det_snr(Kpsd, Kh, tsamples, delta_t, flow)
                                                #LIsnr = det_snr(LIpsd, LIh, tsamples, delta_t, flow)
						Xsnr = det_snr(Xpsd, Xh, tsamples, delta_t, flow)

						if network == 'O3':
							snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2))**0.5
						elif network == 'O4':
							snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2))**0.5
						#This is cosmic explorer
						else:
							snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2)+(Xsnr**2))**0.5

						t1_spin = ((p1x[i]**2 + p1y[i]**2 +s1z[i]**2)**0.5)
						t2_spin = ((p2x[i]**2 + p2y[i]**2 +s2z[i]**2)**0.5)
						

						#'network', 'modes', 'non-aligned spin', 's1', 's2', 'q', 'm1', 'm2', 
						#'redshift', 'optimal snr', 'chirp mass', 'symmetric mass ratio', 'reduced mass', 'chi effective', 'chi precessing'
						my_table.add_row([network, str(mode), spin, t1_spin, t2_spin, q, rmass1, rmass2, redshift, abs(max(snr)),
								chirp[i], sym_ratio[i], redu_mass[i], chi_eff[i], chi_p[i]])

						
				print(my_table['optimal snr'])

#Saving the data?
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#hdf5 file??? To use for efficieny tables + FAR vs SNR + M1 vs M2
#use panda to make a csv file #or gwpy

my_table.remove_rows(slice(0, 3))
print(my_table)
astropy.io.ascii.write(my_table, 'Test_LargeTable.csv', format='csv', overwrite=True)

