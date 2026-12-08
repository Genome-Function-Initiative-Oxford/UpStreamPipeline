#!/usr/bin/env python
# coding: utf-8
############################################################
#### Data pre-processing for plotting using HiCPlotter
############################################################
# Crops the ICE-normalised HiC-Pro matrix of one sample to the region of interest and keeps only the values
# between the lower and upper percentiles, as input for HiCPlotter (heatmap rule, rules/02_plots.smk).
# Usage: pre_process_for_plotting.py <region chr:start-end> <sample> <HiC-Pro folder/> <plots folder>
#                                    <resolution> <lower percentile> <upper percentile>
# HiCPlotter manual: https://gitee.com/simonjyoung/HiCPlotter/raw/master/HiCPlotterManual.pdf
# Emily Georgiades, May 2023

import pandas as pd
import numpy as np
from datetime import datetime
import sys, os, re

now = datetime.now()
dt_string = now.strftime("%d/%m/%Y %H:%M:%S")
print("Script started:",dt_string)


############################################################
# Parameters (from the command line)
############################################################
# The HiC-Pro folder must end with "/" (the paths below are appended to it).
region                  = sys.argv[1]
sample_name             = sys.argv[2]
path_to_hic_results_dir = sys.argv[3]
path_to_plotting_dir    = sys.argv[4]
resolution              = sys.argv[5]
lowerPercentile         = int(sys.argv[6])
upperPercentile         = int(sys.argv[7])
############################################################
# Outputs (in path_to_plotting_dir): <sample>_heatmap_roi.matrix and <sample>_heatmap_roi.bed (input of HiCPlotter)
# and <sample>_heatmap_params.txt (parameters and thresholds, also useful to set the colour range in UCSC).
output_prefix = "%s/%s_heatmap" % (path_to_plotting_dir, sample_name)


# Parameters and thresholds are written to <sample>_heatmap_params.txt.
nlog = open("%s_params.txt" % output_prefix, 'w')
nlog.write("Chosen parameters:\n")
nlog.write("region=%s\n"%region)
nlog.write("sample_name=%s\n"%sample_name)
nlog.write("path_to_hic_results_dir=%s\n"%path_to_hic_results_dir)
nlog.write("path_to_plotting_dir=%s\n"%path_to_plotting_dir)
nlog.write("resolution=%s\n"%resolution)
nlog.write("lowerPercentile=%s\n"%lowerPercentile)
nlog.write("upperPercentile=%s\n\n"%upperPercentile)


############################################################
# Region of interest
############################################################

# Round the ROI values to nearest bin 
def custom_round(x, base=resolution):
    return int(float(base) * round(float(x)/float(base)))

# To ensure entire ROI is covered include 1 bin either side of the rounded values
region = re.split(r":|-", region)
region_chr   = region[0]
region_start = int(region[1])
region_end   = int(region[2])

regionBin = [region_chr, custom_round(region_start-int(resolution)),custom_round(region_end)+int(resolution)]
print("Region to plot:",regionBin)
nlog.write("##########\n")
nlog.write("##########\n")
nlog.write("##########\n\n")
nlog.write("Region to plot: %s\n"%regionBin)


# Import the bed file which states the bin numbers (HiC-Pro abs.bed: chr, start, end, bin number)
bed = pd.read_csv('{}hic_results/matrix/{}/raw/{}/{}_ontarget_{}_abs.bed'.format(path_to_hic_results_dir,
                                                                                 sample_name,
                                                                                 resolution, 
                                                                                 sample_name,
                                                                                 resolution), sep='\t', header=None)
bed.columns = ('chr','start','end','bin')


# Identify the start and end bin for the ROI:
startBin = bed.loc[(bed['chr'] == regionBin[0]) & (bed['start'] >= regionBin[1])].iloc[0,3]
endBin = bed.loc[(bed['chr'] == regionBin[0]) & (bed['start'] < regionBin[2])].iloc[-1,3]
print("start bin =",startBin)
print("end bin =",endBin)
nlog.write("start bin = %s\n"%startBin)
nlog.write("end bin = %s\n"%endBin)


# Import the matrix of interactions between the bins (sparse, upper triangle: bin1, bin2, ICE-normalised count)
matrix = pd.read_csv('{}hic_results/matrix/{}/iced/{}/{}_ontarget_{}_iced.matrix'.format(path_to_hic_results_dir,
                                                                       sample_name,
                                                                       resolution, 
                                                                       sample_name,
                                                                       resolution), header=None,sep='\t')
matrix.columns = ('bin1', 'bin2','iced-int')



# Keep the interactions with both bins in the ROI, and the bins of the ROI.
ROImatrix = matrix[(matrix['bin1'] >= startBin) & (matrix['bin1'] <= endBin) & (matrix['bin2'] >= startBin) & (matrix['bin2'] <= endBin)]
ROIbed = bed[(bed['bin'] >= startBin) & (bed['bin'] <= endBin)]
ROIbed.to_csv('%s_roi.bed' % output_prefix, header=None, sep='\t', index=None)


# Percentile thresholds of the ROI values.
lowerThreshold = np.percentile(ROImatrix['iced-int'], lowerPercentile) 
upperThreshold = np.percentile(ROImatrix['iced-int'], upperPercentile) 

nlog.write("##########\n")
nlog.write("##########\n")
nlog.write("##########\n\n")
nlog.write("lowerThreshold = %s\n"%lowerThreshold)
nlog.write("upperThreshold = %s\n\n"%upperThreshold)
nlog.write("Alternative percentage thresholds for manual setting in UCSC:\n")
nlog.write("1:  %s\n" % np.percentile(ROImatrix['iced-int'], 1))
nlog.write("2:  %s\n" % np.percentile(ROImatrix['iced-int'], 2))
nlog.write("98:  %s\n" % np.percentile(ROImatrix['iced-int'], 98))
nlog.write("99:  %s\n" % np.percentile(ROImatrix['iced-int'], 99))
nlog.close()

# Keep only the interactions between the two thresholds (values outside them are dropped from the matrix).
ROImatrixThreshold = ROImatrix[(ROImatrix['iced-int'] >= lowerThreshold) & (ROImatrix['iced-int'] <= upperThreshold)]
ROImatrixThreshold.to_csv('%s_roi.matrix' % output_prefix, header=None, sep='\t', index=None)

print("Data pre-processed for plotting!")
