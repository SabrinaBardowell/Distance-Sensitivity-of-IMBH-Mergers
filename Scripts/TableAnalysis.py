#If I can figure it out this code will process the data to help make efficiencies and graphs

#I have a little pain in my heart. and my tummy. And in my brain. I would like it if I had the gumption to talk to Rana. But I feel scared. I feel full and slow and ashamed I suppose. :( pretty sad. I want to go home. 
#						-Bobby

#Imports
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
import matplotlib as plt
plt.use('Agg')
import matplotlib.pyplot as pplt
import numpy as np
from gwpy.table import Table
import math
import random
from copy import copy
import scipy as sp
from scipy.signal import get_window
from scipy.stats import truncnorm
from scipy.interpolate import CubicSpline
import astropy
from astropy.io import ascii
import astropy.units as u
from astropy.cosmology import Planck13, z_at_value
from astropy.cosmology import FlatLambdaCDM

from astropy.table import Table, vstack

#Import data
print('<3')

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
Nt = 2 #Number of tables you're loading in

table = []

for i in range(Nt) :
	table.append(Table.read("/home/sabrina.barbaro/DistanceSesitivityProject/condor_jobs/LargeTable_r2." + str(i) + ",.csv", data_start=1)  )
	if i==0 :
		continue
	if i==1 :
		data = vstack([table[i], table[i-1]])
	if i > 1 :
		data = join(data + table[i])

#Make functions to process the data
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
N = 5
Nq = 4
Nm = 5
print('Value Warning: N must be the same N as in Large Waveform Generation script.')
print('Value Warning: Nq must be the same number of mass ratios as in Large Waveform Generation script.')

q_group = data.group_by(['q'])

def choose_parameters(mt, ratio, net = None, mode = None, prec = None):
	'Function to easily choose parameters for a smaller subset of the table'

	para_table = (data.group_by(['total mass'])).groups[mt]	#group by total mass first
	para_table = (para_table.group_by(['q'])).groups[ratio]	#group by mass ratio
	if net:
		para_table = (para_table.group_by(['network'])).groups[net]
	if mode:
		para_table = (para_table.group_by(['modes'])).groups[mode]
	if prec:
		para_table = (para_table.group_by(['non-aligned spin'])).groups[prec]
	
	print( "Total mass = " + str(para_table['total mass'][0]) + 
		" Mass Ratio = " + str(para_table['q'][0]) +
		" Network = " + str(para_table['network'][0]) +
		" Mode = " + str(para_table['modes'][0]) +
		" Precession = " + str(para_table['non-aligned spin'][0]))
	return para_table


def efficiency(snr_array):
	'Simple function that returns the number of events over a set threshold vs those under it'
	
	total = len(snr_array)
	detected = []
	for i in snr_array:
		if i >=11:
			detected.append(i)
	detections = len(detected)
	return (detections/total)	

#Initialize Table
my_table = Table(data = [np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)], names = ['redshift bin', 'efficiency', 'error'])

def efficiency_table(parameterized_table, plot):
	'Funtion that intakes a table with given parameters and calculates the detection efficiency with binomial error'
	'Can also make an efficiency vs redshift plot'

	snr_table =  (parameterized_table).group_by(['redshift'])

	for i in range(N):
		arrsnr = snr_table.groups[i]['optimal snr']
		e = efficiency(arrsnr)
		sigma_e = ((e*(1-e))/len(arrsnr))**0.5
		my_table.add_row([(snr_table.groups[i]['redshift'][0]), e, sigma_e])

		if i ==0:
			my_table.remove_rows(slice(0, 2))

	if plot == True:
		fig1 = pplt.figure()
		ax = fig1.add_subplot(211)
		ax.plot(my_table['redshift bin'], my_table['efficiency'], 'ro')
		ax.errorbar(my_table['redshift bin'],my_table['efficiency'] ,yerr=my_table['error'], color = 'red')
		ax.plot(my_table['redshift bin'], my_table['efficiency'])
		ax.set_title('Efficiency as a Function of Red-Shift (q = ' +
				 str(round(q_group.groups[q]['q'][0], 2)) +
				' mt = ' +str(round(qm_group.groups[t_mass]['total mass'][0], 2))+ ')', 
				fontsize = 20)
		ax.set_xlabel('red-shift', fontsize = 16)
		ax.set_ylabel('efficiency', fontsize = 16)

		def to_dlum(red):
			dlumu = Planck13.luminosity_distance(red)
			dlum = dlumu/ u.Mpc
			return dlum
		
		ax2 = ax.twiny()
		ax2.set_xlim(min(to_dlum(my_table['redshift bin'])), max(to_dlum(my_table['redshift bin'])))
		ax2.set_xlabel('luminosity distance', fontsize = 16)
	
		fig1.savefig('/home/sabrina.barbaro/DistanceSesitivityProject/plots/Efficiency (q = ' + 
				str(round(q_group.groups[q]['q'][0], 2)) + ').png', 
				bbox_inches='tight')
		fig1.clear()

	#my_table.remove_rows(slice(0, (N-2)))


#initialize new table, lol

eff_sens_table = Table(data = [np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)], 
			names = ['parameters?', 'one', 'ten', 'fifty', '90', 'error'])

def efficiency_sensitivity(array):

	efficiency_func = CubicSpline(array['redshift bin'], array['efficiency'])
	percents = [0.01, 0.1, 0.5, 0.9]

	for i in percents:
		if i == efficiency_func(some random var):
		percentage_effs.append(
	percentage_effs = efficiency_func(percents)

	error = ((percentage_effs*(1-percentage_effs))/len(array['efficiency']))**(0.5)

	eff_sens_table.add_row(0, percentage_effs[0], percentage_effs[1], percentage_effs[2], percentage_effs[3], 0)
	eff_sens_table.remove_rows(slice(0, (N-2)))
	return eff_sens_table

#Do an example mt, ratio, net = None, mode = None, prec = None
table_with_parameters = choose_parameters(3, 3, net=3, mode = 0, prec = 1)
table_of_efficiency = efficiency_table(table_with_parameters, plot=False)
efficiency_sensitivity_table = efficiency_sensitivity(my_table)

# Sensitive Volume???
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
'equation for this is integral( e(z) * dV/dz ) dz'

fig1 = pplt.figure()
ax = fig1.add_subplot(211)
func_e = efficiency_table(1,1,False, True, 1)
x = np.linspace(0,1,10)
data_e = func_e(x)
ax.plot(x, data_e)
fig1.savefig('/home/sabrina.barbaro/DistanceSesitivityProject/plots/TestEfficiency.png')

def Vol(t_mass, q, z):
	'function that makes a table of sensitive volume for any given mt and q'
	
	#masses = ((q_group.groups[q]).group_by(['total mass'])).groups[t_mass]
	eff = efficiency_table(q, t_mass, False, True, 1)
	efficiency_binning = eff(z)
	dvdz = Planck13.differential_comoving_volume(z)
	volume = sp.integrate.simps(efficiency_binning*dvdz, z)
	cvolume = np.cumsum(efficiency_binning*dvdz)
	#my_volume = 4*np.pi # (c/H) (1+z)**2 (0.3(1+z**3) + 0.7)**-0.5 *4pi * Dh *cumsum(1/eff)
	gpc_volume = (1/1000)*(volume)**(1/3)
	print(gpc_volume)
	gpc_cvolume = (1/1000)*(cvolume)**(1/3)
	return gpc_cvolume

zed = np.linspace(0, 1.4, 15)

#Try writing your own dV/dz####################

c= 0.306 * 10**6 #Mpc per year
H = Planck13.H0
om = Planck13.Om0
ol = (1-om)
Dh = c/H

def MyVol(t_mass, q, z):
	eff = efficiency_table(q, t_mass, False, True, 1)
	efficiency_binning = eff(z)
	Ething = ( (1+z)**2)* ((om*(1+z**3) + ol)**-0.5)
	dvdz = Dh* Ething *4*np.pi * Dh * np.cumsum(1/Ething)
	volume = sp.integrate.simps(efficiency_binning*dvdz, z)
	cvolume = np.cumsum(efficiency_binning*dvdz)
	gpc_volume = (1/1000)*(volume)**(1/3)
	gpc_cvolume = (1/1000)*(cvolume)**(1/3)
	return gpc_volume, gpc_cvolume

print(MyVol(4,2,zed))

###############################

print(Vol(4, 2, zed))

fig2 = pplt.figure()
ax = fig2.add_subplot(211)
func_v = Vol(3,3,zed)
ax.plot(zed, func_v)
fig2.savefig('/home/sabrina.barbaro/DistanceSesitivityProject/plots/TestVolume.png')

# Number of Events per Year???
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
'equation to find the number of events expected for a given year'

def Num(t_mass, q, z):
	'function that makes a table of sensitive volume for any given mt and q'

	eff = efficiency_table(q, t_mass, False, True, 1)
	efficiency_binning = eff(z)
	dvdz = Planck13.differential_comoving_volume(z)
	rate_time = (0.13)*(1)*((1+z)**(-1))
	num = sp.integrate.simps(efficiency_binning*dvdz*rate_time, z)
	cnum = np.cumsum(efficiency_binning*dvdz*rate_time)
	gpc_num = (1/1000)*(num)**(1/3)
	gpc_cnum = (1/1000)*(cnum)**(1/3)
	return gpc_num, cnum

print(Num(2,2,zed))

