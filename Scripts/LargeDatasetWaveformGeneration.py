#!/cvmfs/oasis.opensciencegrid.org/ligo/sw/conda/envs/igwn-py37/bin/python

### This code is intended to be run in parallel, with something like condor, in order to produce a collection of evenly sampled waveforms across multiple parameters. The PYCBC library will be used to construct these waveforms, with IMRPhenomXPHM. N will be the number of waveforms produced, and therefore the number of condor nodes?

#Imports
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
print('ahhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhhh', 'dontignore me', 'use this to speed up ur code: https://docs.astropy.org/en/stable/table/index.html#module-astropy.table', 'go to performance tips')

crashy crashy goes my code 

import numpy as np
from gwpy.table import Table
import random
from copy import copy
import scipy as sp
from scipy.stats import truncnorm
import astropy
import astropy.units as u
from astropy.cosmology import Planck13, z_at_value
from astropy.cosmology import FlatLambdaCDM

import gwpy
from gwpy.timeseries import TimeSeries
from gwpy.frequencyseries import FrequencySeries
import pycbc.noise
import pycbc.psd
from pycbc.filter import match, interpolate_complex_frequency
from pycbc.filter import matched_filter
from pycbc.waveform import get_td_waveform
from pycbc.waveform import get_fd_waveform
from pycbc.detector import Detector

import argparse


parser = argparse.ArgumentParser()
parser.add_argument("--name")
parser.add_argument("--iterations")
opts = parser.parse_args()

#print(type(int(opts.iterations)))

#Randomized Parameter Arrays
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

N = int(opts.iterations) #this is the number of waveforms and condor jobs
   
#mass variables 
q = np.linspace((1/6), 1, 4)

mt = np.linspace(50, 250, 5)
m1 = []
m2 = []
for masst in range(len(mt)):
	m1.append(np.array(mt[masst]/(1+q)))
	m2.append(np.array(mt[masst] -(m1[masst])))

#spin variables #?
chi1 = truncnorm.rvs(0, 0.8, loc=0.1, size=N)
chi2 = truncnorm.rvs(0, 0.8, loc=0.1, size=N)

chi_theta1 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_theta2 = truncnorm.rvs((-0.5*np.pi), (0.5*np.pi), loc=0.1, size=N)
chi_alpha1 = truncnorm.rvs((0), (2*np.pi), loc=0.1, size=N)
chi_alpha2 = truncnorm.rvs((0), (2*np.pi), loc=0.1, size=N)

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
        if dummy[j] < -0.5:
            dummy[j] = -0.5

#orientation/location variables
dl = np.linspace(100, 10000, N) #in Mpc
z = np.zeros(N)
for i in range(N):
    z[i] += z_at_value(Planck13.luminosity_distance, dl[i]* u.Mpc, zmin= 0.01, zmax = 1.5)

inc = np.random.uniform(-0.5*np.pi, 0.5*np.pi, N) #theta of orbital plane # only pi radians, right?
azi = np.random.uniform(0, 2*np.pi, N)

#observation variables
ra = np.random.uniform(0, 2*np.pi, N)
dec_up = np.random.uniform(-1, 1, N)
dec = (0.5*np.pi) - np.arccos(dec_up)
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

def sample_psds(delta_f):
	Lpsd_r = pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, flow) 
	Vpsd_r = pycbc.psd.AdvVirgo(flen, delta_f, flow)
	Kpsd_r = pycbc.psd.KAGRA(flen, delta_f, flow)
	Xpsd_r = pycbc.psd.CosmicExplorerP1600143(flen, delta_f, flow)
	return

def det_snr(psd, psd_name, hp, tsam, deltt, fl):
	strain = pycbc.noise.noise_from_psd(tsamples, delta_t, psd, seed=127)
	stilde = strain.to_frequencyseries()
	delta_fff = stilde.delta_f
	if (1/hp.duration) < stilde.delta_f:
		delta_fff = (1/hp.duration)
		stilde = interpolate_complex_frequency(stilde, delta_fff)
		resample_psd = sample_psds(delta_fff)
		psd_r = str(psd) + '_r'
		perfect = stilde + hp
		hp.resize(len(stilde))
		snr = pycbc.filter.matched_filter(hp, perfect, psd=psd_r, low_frequency_cutoff=flow)
		print('teehee frequency', 'eeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeee')

	elif (1/hp.duration) >= stilde.delta_f:
		hp = hp.to_frequencyseries(delta_f=delta_fff)
		perfect = stilde + hp
		hp.resize(len(stilde))
		snr = pycbc.filter.matched_filter(hp, perfect, psd=psd, low_frequency_cutoff=flow)
	return snr

#Constant Arrays
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#define some arrays/ constant variables

nets = ['O3', 'O4', 'O5', 'CE'] #? # still unsure of how to implement this before the waveform
all_modes = [[2,2], [2, -2]]
modes = [[[2,2]], all_modes]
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
Xpsd = pycbc.psd.CosmicExplorerP1600143(flen, delta_f, flow)

#Initialize the Table
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

nets_f = ['bl', 'bh','fj']
modes_f = ['bl', 'bh','fj']
spins_f= [True, False,True]
s1 =  np.random.randn(3)
s2 = np.random.randn(3)
z_f= np.random.randn(3)
mt_dummy = np.random.randn(3)
q_f = np.random.randn(3)
m1_f = np.random.randn(3)
m2_f = np.random.randn(3)
rm1_f = np.random.randn(3)
rm2_f = np.random.randn(3)
snr = np.random.randn(3)
chirp_f = np.random.randn(3)
sym_ratio_f = np.random.randn(3)
redu_mass_f = np.random.randn(3)
chi_eff_f = np.random.randn(3)
chi_p_f = np.random.randn(3)
detect = [True, True, True]

my_table = Table(data = [nets_f, modes_f, spins_f, s1, s2, mt_dummy, q_f, m1_f, m2_f, rm1_f, rm2_f, z_f, snr, chirp_f, sym_ratio_f, redu_mass_f, chi_eff_f, chi_p_f, detect],
                names = ['network', 'modes', 'non-aligned spin', 's1', 's2', 'total mass', 'q', 'm1', 'm2', 'rm1', 'rm2', 'redshift', 'optimal snr', 'chirp mass', 'symmetric mass ratio', 'reduced mass', 'chi effective', 'chi precessing', 'detected']
                )

#For Loops 4 Life
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------

for network in nets:
	'''for detectors'''
	# Array of the detector networks that will be used
	print('loop' + str(network))

	for mode in modes:
		'''for higher order modes'''
	        # Specify whether to comupte the waveforms with higher order modes
        	#https://lscsoft.docs.ligo.org/lalsuite/lalsimulation/group___l_a_l_sim_i_m_r_phenom_x__c.html

		for spin in spins:
			'''for aligned spin vs precessing'''
			#Consider spin aligned (only z axis spin) vs precessing waveforms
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

			for m in range(len(mt)):
				'''for masses'''
        	                # Use the randomized masses and red shift them
	                        # The red shifted masses will be given to the waveform families to replicate what earth based detectors hear
				for ratio in range(len(q)):
					mass1 = m1[m][ratio]
					mass2 = m2[m][ratio]				

					chirp = ((mass1*mass2)**(3/5))/((mass1+mass2)**(1/5))
					sym_ratio = (mass1*mass2)/(mass1+mass2)**2
					redu_mass = (mass1*mass2)/(mass1+mass2)
	
					for redshift, dist in zip(z,dl):
						'''for red shift'''
						# Red shift bins from 0 to 1 (maybe higher)
						rmass1 = (1+redshift) * mass1
						rmass2 = (1+redshift) * mass2

						for i in range(N):
							'''Make some waves!'''
							# Will make N waveforms
							# Use a try statement to filter out waveforms we just dont have in the template bank

							try:
	
								hp, hc = get_td_waveform(approximant= 'IMRPhenomXPHM',
											mass1 = rmass1,
											mass2 = rmass2,
											spin1z = s1z[i],
											spin1x = p1x[i],
											spin1y = p1y[i],
											spin2z = s2z[i],
											spin2x = p2x[i],
											spin2y = p2y[i],
											distance = dist,
											delta_t = delta_t,
											f_lower = flow,
											mode_array = mode)
	
								Lh = total_strain(L1, ra[i], dec[i], phase[i], time_coa, hp, hc)
								Hh = total_strain(H1, ra[i], dec[i], phase[i], time_coa, hp, hc)
								Vh = total_strain(V1, ra[i], dec[i], phase[i], time_coa, hp, hc)
								Kh = total_strain(K1, ra[i], dec[i], phase[i], time_coa, hp, hc)
								LIh = total_strain(LIO, ra[i], dec[i], phase[i], time_coa, hp, hc)
								Xh = total_strain(X1, ra[i], dec[i], phase[i], time_coa, hp, hc)
						
								#snrrrrrr

								Lsnr = det_snr(Lpsd, 'Lpsd', Lh, tsamples, delta_t, flow)
								Hsnr = det_snr(Lpsd, 'Hpsd', Hh, tsamples, delta_t, flow)
								Vsnr = det_snr(Vpsd, 'Vpsd', Vh, tsamples, delta_t, flow)
								Ksnr = det_snr(Kpsd, 'Kpsd', Kh, tsamples, delta_t, flow)
								LIsnr = det_snr(Lpsd, 'LIpsd', LIh, tsamples, delta_t, flow)
								Xsnr = det_snr(Xpsd, 'Xpsd', Xh, tsamples, delta_t, flow)
	
								detector_snr = [Lsnr, Hsnr, Vsnr, Ksnr, LIsnr, Xsnr]
								for s in detector_snr:
									if abs(max(s)) <= 4:
										s = 0
		
								if network == 'O3':
									snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2))**0.5
								elif network == 'O4':
									snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2))**0.5
								elif network == 'O5':
									snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2)+(LIsnr))**0.5
								elif network == 'CE':
									snr = ((Lsnr**2)+(Hsnr**2)+(Vsnr**2)+(Ksnr**2)+(LIsnr)+(Xsnr**2))**0.5
		
								if max(abs(snr)) >= 12:
									detected = True
								elif max(abs(snr)) < 12:
									detected = False
	
								#Spin stuff...AGAIN
								chi1_test = chi1[i]
								chi2_test = chi2[i]
								chi_theta1_test = chi_theta1[i]
								chi_theta2_test = chi_theta2[i]
	
								chi_eff = (chi1_test*np.cos(chi_theta1_test) + ratio*chi2_test*np.cos(chi_theta2_test)) / (1 + ratio)
								chi_p = np.max([(chi1_test*np.sin(chi_theta1_test)), 
									(((4*ratio + 3)/(4 +3*ratio))*ratio*chi2_test*np.sin(chi_theta2_test))])
	
								t1_spin = ((p1x[i]**2 + p1y[i]**2 +s1z[i]**2)**0.5)
								t2_spin = ((p2x[i]**2 + p2y[i]**2 +s2z[i]**2)**0.5)
														
								#'network', 'modes', 'non-aligned spin', 's1', 's2', 'q', 'm1', 'm2', 
								#'redshift', 'optimal snr', 'chirp mass', 'symmetric mass ratio', 'reduced mass', 'chi effective', 
								#'chi precessing', 'detected'
								my_table.add_row([network, str(mode), spin, t1_spin, t2_spin, mt[m], q[ratio], mass1, mass2, 
										rmass1, rmass2, redshift, max(abs(snr)), chirp, sym_ratio, redu_mass, chi_eff, chi_p, 
										detected])
								print(str(mode))
							except:
								print('Oh no, we dont have a waveform!')
								print('The mass values are ' + str(rmass1) + ' ' + str(rmass2) + ' and the redshift is ' + str(redshift))
								print('Does that make sense?')

						
				print(my_table['optimal snr', 'redshift'])

#Saving the data?
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#hdf5 file??? To use for efficieny tables + FAR vs SNR + M1 vs M2
#use panda to make a csv file #or gwpy

my_table.remove_rows(slice(0, 3))
print(my_table)
astropy.io.ascii.write(my_table, 'LargeTable_r2.'+str(opts.name)+'.csv', format='csv', overwrite=True)

