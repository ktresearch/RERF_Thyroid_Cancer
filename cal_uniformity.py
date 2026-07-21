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

chrid = str(sys.argv[1])

stat_file = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/230511_qc_results.txt'
depth_dir = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/depth_WES'
#target_bed = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/230510_targetgenes_hg19.bed'
depth_file = f'230517_average_depth.txt'
outputfile_uni = f'uniformity_WES/230518_uniformity_chr{chrid}.txt'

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

ave_depth = {}
with open(depth_file) as f:
    header, *lines = f.readlines()
    for line in lines:
        cols = line.strip().split('\t')
        samplename = cols[0]
        chrid_info = cols[1]
        if chrid == chrid_info:
            ave = float(cols[2])
            ave_depth.setdefault(samplename, {})
            ave_depth[samplename].setdefault(chrid_info, ave)

files = glob.glob(f'{depth_dir}/*')
with open(outputfile_uni, 'w') as out:
    print('SampleID\tChromosome\tAverage_depth\tUniformity100\tUniformity75\tUniformity50\tuniformity25\tLength\tHospital\tPeriod', file = out)
    for file in files:
        samplename = file.split('/')[-1].split('_')[0]
        print(samplename)
        length = 0
        uni100 = 0
        uni75 = 0
        uni50 = 0
        uni25 = 0
        with open(file) as f:
            for line in f:
                cols = line.strip().split('\t')
                if chrid != cols[0]:
                    continue
                depth_info = int(cols[2])
                length += 1
                if depth_info >= ave_depth[samplename][chrid]:
                    uni100 += 1
                if depth_info >= ave_depth[samplename][chrid] * 0.75:
                    uni75 += 1
                if depth_info >= ave_depth[samplename][chrid] * 0.5:
                    uni50 += 1
                if depth_info >= ave_depth[samplename][chrid] * 0.25:
                    uni25 += 1
        uni100_per = (uni100 / length) * 100
        uni75_per = (uni75 / length) * 100
        uni50_per = (uni50 / length) * 100
        uni25_per = (uni25 / length) * 100
        print(f'{samplename}\t{chrid}\t{ave_depth[samplename][chrid]}\t{uni100_per}\t{uni75_per}\t{uni50_per}\t{uni25_per}\t{length}\t{hospital[samplename]}\t{period[samplename]}', file = out)
