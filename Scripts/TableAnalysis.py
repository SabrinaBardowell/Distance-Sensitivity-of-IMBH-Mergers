#If I can figure it out this code will process the data to help make efficiencies and graphs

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
from astropy.io import ascii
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

#Import data
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

data = ascii.read("Test_LargeTable.csv", data_start=1)  
snr = np.array(data['optimal snr'])

#Do things with data
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def efficiency(snr_array):
	total = len(snr_array)
	detected = []
	for i in snr_array:
		if i >=12:
			detected.append(i)
		detections = len(detected)
	return (detections/total)

e = efficiency(snr)
print(e)
	
	



