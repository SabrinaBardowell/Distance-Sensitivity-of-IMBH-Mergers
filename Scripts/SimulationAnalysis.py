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
from scipy import stats
from scipy.interpolate import CubicSpline
import astropy
from astropy.io import ascii
import astropy.units as u
from astropy.cosmology import Planck13, z_at_value
from astropy.cosmology import FlatLambdaCDM

import time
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

N = 5
Nq = 4
Nm = 5
print('Value Warning: N must be the same N as in Large Waveform Generation script.')

#Make functions to process the data
#Choose parameters to make smaller tables
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def choose_parameters(mt, ratio, net, mode, prec):
	'Function to easily choose parameters for a smaller subset of the table'

	para_table = (data.group_by(['total mass'])).groups[mt] #group by total mass first
	para_table = (para_table.group_by(['q'])).groups[ratio] #group by mass ratio
	#filtered_table = copy(para_table)
	para_table = (para_table.group_by(['network'])).groups[net]
	para_table = (para_table.group_by(['modes'])).groups[mode]
	para_table = (para_table.group_by(['non-aligned spin'])).groups[prec]

	print( "Total mass = " + str(para_table['total mass'][0]) +
		" Mass Ratio = " + str(para_table['q'][0]) +
		" Network = " + str(para_table['network'][0]) +
		" Mode = " + str(para_table['modes'][0]) +
		" Precession = " + str(para_table['non-aligned spin'][0]))

	return para_table


#Efficiency function, detected/total
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
def efficiency(snr_array):
	'Simple function that returns the number of events over a set threshold vs those under it'
	
	total = len(snr_array)
	detected = []
	for i in snr_array:
		if i >=11:
			detected.append(i)
	detections = len(detected)
	return (detections/total)	

#Make a table of efficiencies according to redshift bin for given parameters
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#Initialize Table
my_table = Table(data = [[[0,2], [0,3]], np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)], names = ['parameters','redshift bin', 'efficiency', 'error'])

def efficiency_table(parameterized_table, plot):
	'Funtion that intakes a table with given parameters and calculates the detection efficiency with binomial error'
	'Can also make an efficiency vs redshift plot'

	snr_table =  (parameterized_table).group_by(['redshift'])

	for i in range(N):
		arrsnr = snr_table.groups[i]['optimal snr']
		e = efficiency(arrsnr)
		sigma_e = ((e*(1-e))/len(arrsnr))**0.5
		my_table.add_row([(snr_table['total mass'][0], snr_table['q'][0]), (snr_table.groups[i]['redshift'][0]), e, sigma_e])

		if i ==0:
			my_table.remove_rows(slice(0, 2))

		if plot == True:
			fig1 = pplt.figure()
			ax = fig1.add_subplot(211)
			ax.plot(my_table['redshift bin'], my_table['efficiency'], 'ro')
			ax.errorbar(my_table['redshift bin'],my_table['efficiency'] ,yerr=my_table['error'], color = 'red')
			ax.plot(my_table['redshift bin'], my_table['efficiency'])
			ax.set_title('Efficiency as a Function of Red-Shift (q = ' +
					 str(round(snr_table['q'][0], 2)) +
					' mt = ' +str(round(snr_table['total mass'][0], 2))+ ')', 
					fontsize = 20)
			ax.set_xlabel('red-shift', fontsize = 16)
			ax.set_ylabel('efficiency', fontsize = 16)

			def to_dlum(red):
				dlumu = Planck13.luminosity_distance(red)
				dlum = dlumu/ u.Mpc
				return dlum
		
			ax2 = ax.twiny()
			ax2.set_xlim(min(to_dlum(my_table['redshift bin'])), max(to_dlum(my_table['redshift bin'])))
			ax2.set_xlabel('luminosity distance (Mpc)', fontsize = 16)
		
			fig1.savefig('/home/sabrina.barbaro/DistanceSesitivityProject/plots/Efficiency'+str(snr_table['network'][0])+' (q = ' + 
					str(round(snr_table['q'][0], 2)) + '), (mt = '+ str(round(snr_table['total mass'][0], 2)) +'.png', 
					bbox_inches='tight')
			fig1.clear()

#my_table.remove_rows(slice(0, (N-2)))

#Find the sensitivity distance at different efficiency thresholds
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#initialize new table, lol

eff_sens_table = Table(data = [['fevdc', 'dvrfed'], np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)], 
			names = ['mass_t, q', 'one', 'ten', 'fifty', 'ninety']) 
#x_value = []

def efficiency_sensitivity(array):
	
	x_value = []
	efficiency_func = CubicSpline(array['redshift bin'], array['efficiency'])

	percents = [0.01, 0.1, 0.5, 0.9]

	for i in percents:
		'''a = np.empty(10000)
		a.fill(i)
		xs = np.linspace(0, 5, 10000) ###DONT FORGET TO MAKE THIS THE MAX Z VALUE	
		eff_intersect = efficiency_func(xs)
		x_temp = []

		for num in range(10000):	
			if round(a[num], 3) == round(eff_intersect[num], 3):
				x_temp.append(xs[num])

			else:
				continue

		x_value.append(np.sum(x_temp)/len(x_temp))'''
		print(efficiency_func(100), efficiency_func(0.5), efficiency_func(1), efficiency_func(1.5))
		percentage = efficiency_func.solve(i)
		quick_check = efficiency_func(percentage)
		print(percentage, quick_check)
		try:
			#if round(quick_check, 2) == round(i, 2):
			x_value.append(percentage.max()) if percentage.max() > 0 else x_value.append(0)
		except IndexError:
			x_value.append(0)
		except ValueError:
			x_value.append(0)

	eff_sens_table.add_row([str(my_table['parameters'][0]), x_value[0], x_value[1], x_value[2], x_value[3]])
	eff_sens_table.remove_rows(slice(0, 2))
	x_value = []
	return eff_sens_table

#Do an example mt, ratio, net = None, mode = None, prec = None
'''table_with_parameters = choose_parameters(4,3, net=0, mode = 0, prec = 1)
table_of_efficiency = efficiency_table(table_with_parameters, plot=False)
efficiency_sensitivity_table = efficiency_sensitivity(my_table)
print(efficiency_sensitivity_table)'''

# Sensitive Volume???
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
'equation for this is integral( e(z) * dV/dz ) dz'

def Vol(z):
	'function that makes a table of sensitive volume for any given mt and q'

	tavola = my_table
	efficiency_func = CubicSpline(tavola['redshift bin'], tavola['efficiency'])
	efficiency_binning = efficiency_func(z)
	dvdz = Planck13.differential_comoving_volume(z)
	volume = sp.integrate.simps(efficiency_binning*dvdz*(4*np.pi*u.sr), z)
	cvolume = sp.integrate.cumtrapz(efficiency_binning*dvdz*(4*np.pi), x=z)
	gpc_volume = (1/1000)*(3/(4*np.pi))*(volume)**(1/3)
	gpc_cvolume = (1/1000)*(3/(4*np.pi))*(cvolume)**(1/3)
	return gpc_volume

zed = np.linspace(0, 1.4, 15)

# Number of Events per Year???
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
'equation to find the number of events expected for a given year'

def Num(z):
	'function that makes a table of sensitive volume for any given mt and q'

	#eff = efficiency_table(q, t_mass, False, True, 1)
	#efficiency_binning = eff(z)
	tavola = my_table
	efficiency_func = CubicSpline(tavola['redshift bin'], tavola['efficiency'])
	efficiency_binning = efficiency_func(z)
	dvdz = Planck13.differential_comoving_volume(z)
	rate_time = (0.13)*(1)*((1+z)**(-1))
	num = sp.integrate.simps(efficiency_binning*dvdz*rate_time, z)
	cnum = np.cumsum(efficiency_binning*dvdz*rate_time)
	gpc_num = (1/1000)*(3/(4*np.pi))*(num)**(1/3)
	gpc_cnum = (1/1000)*(3/(4*np.pi))*(cnum)**(1/3)
	return gpc_num

#print(Num(zed))
#print(my_table['parameters'][0])

#Rate Upper Limit
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

R_ninety = (2.3)/(Vol(zed)) # one year
#print(R_ninety)

table_with_parameters = choose_parameters(0, 0, net=0, mode = 0, prec = 0)
table_of_efficiency = efficiency_table(table_with_parameters, plot=False)
efficiency_sensitivity_table = efficiency_sensitivity(my_table)

v = Vol(zed)
n = Num(zed)
r = R_ninety

#print(v, n, r, 'vol, num, 90rate')
print('efficiency sensitivity table')
print(efficiency_sensitivity_table)

okay_okay = Table(data = [[v], [n], [r]],
                        names = ['Sensitive Distance','Number of Events','Rate Upper Limit'])

# Now Use loops to find these values for all parameter combinations
# Make cute graphs for Alan
# Fizzicks
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#
#
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
'''print(data.group_by(['network']).groups.keys)
matilda_rows = []

for vmass in range(len((data.group_by(['total mass'])).groups)):	

	for vq in range(len((data.group_by(['q'])).groups)):

		for vnet in range(len(data.group_by(['network']).groups)):
			print('vnet', vnet)

			for vmode, vprec in zip(range(len((data.group_by(['modes'])).groups)), reversed(range(len((data.group_by(['non-aligned spin'])).groups)))):
				
				my_table = Table(data = [[[0,2], [0,3]], np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)], 
						names = ['parameters','redshift bin', 'efficiency', 'error'])
				eff_sens_table = Table(data = [['fevdc', 'dvrfed'], np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2), np.linspace(0,1,2)],
							names = ['mass_t, q', 'one', 'ten', 'fifty', 'ninety'])
				

				table_with_parameters = choose_parameters(vmass, vq, net=vnet, mode = vmode, prec = vprec)
				table_of_efficiency = efficiency_table(table_with_parameters, plot=True)
				efficiency_sensitivity_table = efficiency_sensitivity(my_table)
				zed = np.linspace(0, 1.4, 15)
				sens_vol = Vol(zed)
				evennum = Num(zed)
				r_ninety = (2.3)/((Vol(zed))) # one year
							
				print(table_with_parameters['network'][0])	
				matilda_rows.append([table_with_parameters['total mass'][0], table_with_parameters['q'][0], table_with_parameters['network'][0],
							vprec, efficiency_sensitivity_table['fifty'], efficiency_sensitivity_table['ninety'], sens_vol, evennum, r_ninety])		

matilda_table = Table(rows = matilda_rows, names = ['TMass', 'Q', 'Network', 'mode prec','50%', '90%', 'Distance Sens', 'Event Number', 'R90'])
print(type(matilda_table))
print(matilda_table)
astropy.io.ascii.write(matilda_table, 'Matilda.csv', format='csv', overwrite=True, fast_writer=False)'''

matilda_table = Table.read('Matilda.csv')
#print(((((matilda_table.group_by(['TMass']).groups[4]).group_by(['Q']).groups[3]).group_by(['Network']).groups[1]).group_by(['mode prec']).groups[0]))

a = (matilda_table.group_by(['Network']).groups[2])['90%']
a = (a[np.nonzero(a)])
Dist90 = np.quantile(a, 0.1)
print(Dist90)

def to_dlum(red):
	dlumu = Planck13.luminosity_distance(red)
	dlum = dlumu/ u.Mpc
	return dlum

def volumee(redz):
	v = (4/3)*np.pi*to_dlum(redz)**3
	print(v)
	return v

print('O4', (2.3/volumee(Dist90)))

#Graphy Graphy
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#Choose the initial values

'''graphing_table = (matilda_table.group_by(['Network']).groups[0])
graphing_table = (graphing_table.group_by(['mode prec']).groups[0])


for e, qq in enumerate(graphing_table['Q']):
	mass = []
	dist = []
	masses = np.array(graphing_table.group_by(['TMass']).groups.keys)
	for i in range(len(masses)):
		mass.append(masses[i][0])
	
		#mask = obs_by_name.groups.keys['name'] == 'M101'
		#print(obs_by_name.groups[mask])
		random = (((graphing_table.group_by(['TMass']).groups[i])))
		print(random.groups[e].keys['Q']) #random.group_by(['Q']).groups[e]
		random = ((random.groups[e].keys['Q'])['Distance Sens'])
		dist.append(np.array(random)[1])

	print(len(dist), len(mass))

	line1 = CubicSpline(mass, dist)
	del dist
	del mass'''

mass = []
masses = np.array(matilda_table.group_by(['TMass']).groups.keys)
for i in range(len(masses)):
	mass.append(masses[i][0])

def choose_pain(net, mode, qq):
	'Function to easily choose sampled variables and make lines of dist sensitivity vs mass'

	dist = []
	cry_table = (matilda_table.group_by(['Network'])).groups[net]
	cry_table = (cry_table.group_by(['mode prec'])).groups[mode] #group by mass ratio
	
	#for e, qq in enumerate(cry_table['Q']):	
	cry_table = cry_table.group_by(['Q']).groups[qq]
	#print('cry_table')
	#print(cry_table)

	for i in range(len(cry_table['Distance Sens'])):
		dist.append(np.array(cry_table['Distance Sens'])[i])

	print(mass, dist)
	line = CubicSpline(mass, dist)
	del dist

	return line	

#make the plot
line1 = choose_pain(1, 0, 0)
line2 = choose_pain(1, 0, 1)
line3 = choose_pain(1, 0, 2)
line4 = choose_pain(1, 0, 3)


fig1 = pplt.figure()
ax = fig1.add_subplot(211)

mass_array = [50, 100, 150, 200, 250, 300, 350, 400]

ax.loglog(mass_array, line1(mass_array), color = 'red', label= 'q = 0.17 ')
ax.loglog(mass_array, line2(mass_array), color = 'blue', label= 'q = 0.44 ')
ax.loglog(mass_array, line3(mass_array), color = 'magenta', label= 'q = 0.72 ')
ax.loglog(mass_array, line4(mass_array), color = 'green', label= 'q = 1 ')

ax.set_title('O3 50% Sensitivity Distance', fontsize = 20)
ax.set_xlabel('Total Mass ($M_\u2609$)', fontsize = 16)
ax.set_ylabel('Sensitivity Distance (z)', fontsize = 16)
ax.legend()
fig1.savefig('/home/sabrina.barbaro/DistanceSesitivityProject/plots/50pOExtrapolatedLog3.png', bbox_inches='tight')
fig1.clear()

