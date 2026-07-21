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

bam_dir = '/Volumes/RERF_Immunology/RERF/SP_PHD_U3/Genomon2_analysis_results/result_Exome/bam'
target_bed_file = '/Volumes/RERF_Immunology/RERF/RERF_Thyroid_cancer/SureSelect_Human_All_Exon_V6_edited/S07604514_Covered_edited.bed'

dirs = glob.glob(f'{bam_dir}/*')
for dir in dirs:
    samplename = dir.split('/')[-1]
    print(samplename)
    subprocess.run(f'samtools depth -a -b {target_bed_file} {dir}/{samplename}.markdup.bam > depth_BRAF/{samplename}_depth_BRAF.txt', shell = True)
    subprocess.run(f'samtools depth -a -b {target_bed_file} {dir}/{samplename}.markdup.bam > depth_WES/{samplename}_depth_WES.txt', shell = True)
