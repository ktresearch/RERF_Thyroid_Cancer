# -*- coding: utf-8 -*-
"""
Created on Wed May 10 2023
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

bam_dir = '/Volumes/RERF_Immunology/RERF/SP_PHD_U3/Genomon2_analysis_results/result_Exome/bam'
target_bed_file = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/SureSelect_Human_All_Exon_V6_edited/S07604514_Covered_edited.bed'

dirs = glob.glob(f'{bam_dir}/*')
for dir in dirs:
    samplename = dir.split('/')[-1]
    print(samplename)
    subprocess.run(f'samtools depth -a -b {target_bed_file} {dir}/{samplename}.markdup.bam > depth_BRAF/{samplename}_depth_BRAF.txt', shell = True)
    subprocess.run(f'samtools depth -a -b {target_bed_file} {dir}/{samplename}.markdup.bam > depth_WES/{samplename}_depth_WES.txt', shell = True)
