# -*- coding: utf-8 -*-
"""
Created on Wed May 17 2023
@author: Kousuke Tanimoto@RERF
"""

import sys
import re
import os
import copy
import subprocess
import glob
import json
import matplotlib.pyplot as plt
import pandas as pd
import scipy.stats as st
import seaborn as sns
from statannot import add_stat_annotation
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.plotting import add_at_risk_counts
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter
#from numba import jit
import matplotlib
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib import gridspec
import numpy as np
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from decimal import Decimal, ROUND_HALF_UP, ROUND_HALF_EVEN

chrid_list = ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', 'X', 'Y']

stat_file = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/230511_qc_results.txt'
depth_dir = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/depth_WES'
#target_bed = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/230510_targetgenes_hg19.bed'
depth_file = f'230517_average_depth.txt'

mapped = {}
hospital = {}
period = {}
samplelist = []
with open(stat_file) as f:
    header, *lines = f.readlines()
    for line in lines:
        cols = line.strip().split('\t')
        samplename = cols[0]
        mapped_reads = cols[4]
        hospital_info = cols[1]
        if cols[2] == '1':
            period_info = '-1975'
        elif cols[2] == '2':
            period_info = '1976-2000'
        elif cols[2] == '3':
            period_info = '2001-'
        else:
            print('Period Error!')
        mapped.setdefault(samplename, int(mapped_reads))
        hospital.setdefault(samplename, hospital_info)
        period.setdefault(samplename, period_info)
        samplelist.append(samplename)

files = glob.glob(f'{depth_dir}/*')
with open(outputfile, 'w') as out:
    print('SampleID\tChromosome\tAverage_depth', file = out)
    for chrid in chrid_list:
        print(chrid)
        for file in files:
            samplename = file.split('/')[-1].split('_')[0]
            print(samplename)
            length = 0
            depth_sum = 0
            with open(file) as f:
                for line in f:
                    cols = line.strip().split('\t')
                    if chrid != cols[0]:
                        continue
                    depth_info = int(cols[2])
                    length += 1
                    depth_sum += depth_info
            depth_ave = depth_sum / length
            print(f'{samplename}\t{chrid}\t{depth_ave}', file = out)
