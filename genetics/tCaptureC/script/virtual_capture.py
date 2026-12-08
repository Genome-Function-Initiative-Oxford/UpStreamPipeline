#!/usr/bin/env python
# coding: utf-8

# -------------------------------------------
# ## Virtual Capture Plotting from Tiled-C ##
# -------------------------------------------
# May 2023    
# Emily Georgiades

# In summary this script takes the output from HiCPro,
# and filters for interactions with your viewpoint of interest.
# You can specify multiple replicates and samples, these will be 
# grouped and plotted on the same figure.
# Called by the virtual_capture rule (rules/02_plots.smk); writes one PNG.

# For reference:
# Alpha globin enhancer coordinates (mm39):
    # R2 region = ['chr11','32200546','32201851']
    # R1 region = ['chr11','32195028','32196147']
    # R3 region = ['chr11','32206048','32207191']
    # Rm region = ['chr11','32215011','32215922']
    # R4 region = ['chr11','32218783','32219689']

    
##############################################
# START
##############################################  
    
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import interpolate
import numpy as np
import itertools
import warnings
import sys, os, re

# Silence the pandas warnings about assigning columns to filtered data frames.
warnings.filterwarnings("ignore")

##############################################
# PARAMETERS
##############################################
# Usage: virtual_capture.py <viewpoint chr:start-end> <resolution> <bins to plot> <HiC-Pro matrix folder>
#                           <output png> <conditions, comma-separated> <genome> <sample> [<sample> ...]

# Specify viewpoint coordinates
view_point = re.split(r":|-", sys.argv[1])

# Specify resolution
resolution = int(sys.argv[2])

# Specifiy how many bins you want to plot
plotWindow = int(sys.argv[3]) 

# Directory containing matrix files (HiC-Pro hic_results/matrix):
directory_orig = sys.argv[4]

# Output plot
output_png = sys.argv[5]

# Conditions: each sample is grouped under the first condition found in its name
conditions = sys.argv[6].split(',')

# Genome (plot title)
genome = sys.argv[7]

# Samples (used for plot titles etc)
sampleNames = sys.argv[8:]

# ICE-normalised matrix of each sample at this resolution
matrixFiles = [os.path.join(directory_orig, s, "iced", str(resolution), "%s_ontarget_%d_iced.matrix" % (s, resolution)) for s in sampleNames]

# Bedfile containing bin coordinates (this should be identical for all samples so just choose one)
bedFile = os.path.join(directory_orig, sampleNames[0], "raw", str(resolution), "%s_ontarget_%d_abs.bed" % (sampleNames[0], resolution))

##############################################
# INTERACTIONS OF THE VIEWPOINT
##############################################

# Round the ROI values to nearest bin 
def custom_round(x, base=resolution):
    return int(base * round(float(x)/base))

# Start of the viewpoint bin (the viewpoint start rounded to the nearest bin boundary).
regionBin = [view_point[0],(custom_round(view_point[1])),(custom_round(view_point[2]))]

print("Viewpoint in contained within this region:",regionBin)
print("Region coordinates:", regionBin[0],":", int(regionBin[1]-((plotWindow/2)*resolution)),"-", int(regionBin[1]+((plotWindow/2)*resolution)))

# Bin numbers (HiC-Pro abs.bed: chr, start, end, bin number); find the bin that starts at the viewpoint bin start.
bed = pd.read_csv(bedFile, sep='\t', header=None)
bed.columns = ('chr', 'start' , 'end', 'bin')
BOI = bed.loc[(bed["chr"] == regionBin[0]) & (bed["start"] == regionBin[1])]
viewpointBin = BOI.iloc[0]['bin']

print("Bin containing viewpoint =", viewpointBin)

# Bins plotted: plotWindow/2 bins either side of the viewpoint bin.
binLimits = list(range((viewpointBin+1-plotWindow/2).astype(int), (viewpointBin+plotWindow/2).astype(int)))

toPlot = pd.DataFrame(columns = ['partnerBin'])
toPlot['partnerBin'] = binLimits

# For each sample, select only interactions from viewpoint.
# The matrix is the upper triangle (bin1, bin2, ICE count), so the viewpoint can be in either column; the partner
# bin is the other one. One column per sample, empty where there is no interaction.
for i, j in zip(matrixFiles,sampleNames):
    matrix = pd.read_csv(i, sep='\t', header=None)
    matrix.columns = ('bin1', 'bin2' , 'int')
    
    BOI_interactions = matrix.loc[(matrix['bin1'] == viewpointBin) | (matrix['bin2'] == viewpointBin)]
    BOI_interactions['partnerBin'] = (BOI_interactions['bin1']+ BOI_interactions['bin2']) - viewpointBin
    
    sortedBins = BOI_interactions.sort_values('partnerBin')
    sortedBinsfiltered = (sortedBins.loc[(sortedBins['partnerBin'] > (viewpointBin - plotWindow/2)) & (sortedBins['partnerBin'] < (viewpointBin + plotWindow/2))]).reset_index()
    colSelect = sortedBinsfiltered[['partnerBin','int']]
    colSelect.columns = ('partnerBin',j)
    toPlot = pd.merge(toPlot, colSelect, how="left", on="partnerBin")
    

##############################################
# NORMALISATION AND SMOOTHING
############################################## 
    
# Calculate the total interactions for each sample for normalisation (within the plotted window), and scale
# every sample to the sample with the fewest interactions.
add = toPlot[sampleNames].sum()

divided = add/add.min()


# Create new columns for normalised values
for i, j in zip(sampleNames,divided):
    newName = i + "_norm"
    toPlot[newName] = toPlot[i]/j

# Using a rolling mean to smooth across datapoints (mean of each bin and the previous one)
for i in sampleNames:
    newName = i + "_smooth"
    toPlot[newName] = toPlot[(i + "_norm")].rolling(2).mean()
    
##############################################
# PLOTTING USING SEABORN
############################################## 

# Select only the columns containing the normalised, smoothed data
toPlotFinal = toPlot.loc[:, toPlot.columns.str.contains('smooth')]
toPlotFinal['partnerBin'] = binLimits          

# Melt dataframe in order to group replicates by condition (long format: partnerBin, sample column, value)
options = '|'.join(conditions)
melting= pd.melt(toPlotFinal, ['partnerBin'])
melting["Condition"] = melting['variable'].str.extract("("+options+")")[0]


# Plot the data
sns.set_theme(style="white")

sns.lineplot(x='partnerBin', 
             y='value', 
             hue='Condition', # plots halos around mean.
             estimator='mean', # mean is the default estimator for halo
             errorbar=('ci', 95), # 95% CI is the default setting, can be changed
             data=melting).set(title='Virtual Capture-C\nviewpoint: {} ({})'.format(' '.join(view_point), genome))

plt.xlabel('bin')
plt.ylabel('Normalised interaction frequency')

# Save plot
plt.savefig(output_png)
