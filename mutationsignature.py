# -*- coding: utf-8 -*-
"""
Created on Wed Mar 2 2022

@author: KT
"""

import sys
import re
import os
import copy
import subprocess
import glob
import json
import matplotlib.pyplot as plt
from matplotlib import gridspec
import matplotlib
from matplotlib.colors import ListedColormap, BoundaryNorm
import pandas as pd
import numpy as np
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from decimal import Decimal, ROUND_HALF_UP, ROUND_HALF_EVEN
from matplotlib.backends.backend_pdf import PdfPages

ref_dir = '/Volumes/imacpro_external_hdd1/datasets/genome_hg19'
patternfile = '/Volumes/imacpro_external_hdd1/data_analysis_mac/ACTMed/CRC_tommo14k/mutationsignature_pattern_template.txt'

chr_list = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 'X']

##棒グラフ縦向き mutation signature用
def barplot_vertical_ms(ax, df, colorlist, xlabel, ylabel, i):
    #sns.barplot(x = df.iloc[0:, 0], y = df.columns, ax = ax)
    #offsets = np.zeros(df.shape[1], dtype = df.values.dtype)
    #print(df.columns, df.iloc[index, :])
    ax.bar(df.columns, df.iloc[i, :], color = colorlist)
    ax.set_xticks(np.arange(df.shape[1]), minor = True)
    ax.set_xticks(np.arange(df.shape[1]) + 0.5, minor = False)
    ax.set_xticklabels(xlabel, rotation = 90, weight = 'bold', minor = True)
    ax.set_xticklabels([], minor = False)
    ax.set_xlim(-0.5, df.shape[1] - 0.5)
    y_ticks = ax.get_yticks()
    if ylabel != 'percentage':
        y_ticks_edited = []
        for val in y_ticks:
            if int(val) >= 10 or int(val) == 0:
                y_ticks_edited.append(Decimal(str(val)).quantize(Decimal('1'), rounding = ROUND_HALF_UP))
            else:
                y_ticks_edited.append(Decimal(str(val)).quantize(Decimal('0.1'), rounding = ROUND_HALF_UP))
        ax.set_yticklabels(y_ticks_edited, weight = 'bold', fontsize = 12)
    else:
        ax.set_yticklabels(y_ticks, weight = 'bold', fontsize = 12)
    ax.set_ylabel(ylabel, weight = 'bold', fontsize = 15)
    sampleid = df.index[i]
    #print(sampleid)
    ax.set_title(sampleid, pad = 45, weight = 'bold')
    ax.tick_params(which = 'both', length = 0)
##棒グラフ縦向き　ここまで

##カテゴリカルヒートマップ mutation signature用
def heatmap_categorical_ms(fig, ax, df, category, colorlist, xlabel, ylabel):
    #cmap = plt.get_cmap('tab10', len(category)) ##いずれか一方を使用
    cmap = ListedColormap(colorlist) ##いずれか一方を使用
    bounds = np.linspace(-0.5, len(category) - 0.5, len(category) + 1)
    norm = BoundaryNorm(bounds, len(category))
    fmt = matplotlib.ticker.FuncFormatter(lambda x, pos: category[norm(x)])

    im = ax.matshow(df, aspect = 'auto', cmap = cmap, norm = norm)
    ##mutation signatureの場合、以下のカラーバーは不要
    #cax = fig.add_axes((cbar_pos[0], cbar_pos[1], cbar_pos[2], cbar_pos[3]))
    #cbar = fig.colorbar(im, ax = ax, ticks = np.arange(0, len(category)), format = fmt, cax = cax)
    #cbar.ax.tick_params(labelsize = 10)
    #cbar.set_label(cbar_label)

    #ax.set_xticks(np.arange(df.shape[1]))
    ax.set_xticks(np.arange(df.shape[1]), minor = True)
    ax.set_xticks(np.arange(df.shape[1]) + 0.5, minor = False)
    #ax.set_yticks(np.arange(df.shape[0]))
    ax.set_yticks(np.arange(df.shape[0]), minor = True)
    ax.set_yticks(np.arange(df.shape[0]) + 0.5, minor = False)
    fontproperties = {'weight': 'bold', 'fontsize': 20, 'rotation': 0}
    ax.set_xticklabels(xlabel, fontproperties, minor = True)
    ax.set_xticklabels([], minor = False)
    #ax.xaxis.tick_bottom() ##x軸ラベルをヒートマップの下に表示させる場合に必要
    ax.set_yticklabels(ylabel, minor = True)
    ax.set_yticklabels([], minor = False)

    ax.tick_params(which = 'both', length = 0)
    #ax.grid(color = gridcolor, linewidth = linewidth)

    return ax
##カテゴリカルヒートマップ　ここまで


pattern_list = []
with open(patternfile) as f:
    for line in f:
        line = re.sub('\[|\]|\>', '', line)
        pattern_tmp = line[0] + line[1] + line[3] + line[2]
        pattern_list.append(pattern_tmp)


def mutsig(dir):

    subprocess.run(f'mkdir {dir}/mutationsignature', shell = True)

    files = glob.glob(f'{dir}/*.txt')
    for file in files:
        if re.search('_maf_', file):
            maffile = file

    pattern_count = {}
    samplelist = []
    output_pattern = f'{dir}/mutationsignature/mutation_pattern.txt'
    output_count = f'{dir}/mutationsignature/pattern_count.txt'
    with open(output_pattern, 'w') as out:
        for i, chr_num in enumerate(chr_list):
            with open(ref_dir + '/chr' + str(chr_num) + '.seq') as f:
                refseq = f.readlines()[0].strip()
            with open(maffile) as f:
                header, *lines = f.readlines()
                for line in lines:
                    cols = line.strip().split('\t')
                    chr = cols[1]
                    pos = int(cols[2])
                    ref = cols[4]
                    alt = cols[5]
                    sampleid = cols[9]
                    samplelist.append(sampleid)
                    if len(ref) != len(alt):
                        continue
                    if len(ref) != 1:
                        continue
                    if chr != str(chr_num):
                        continue
                    tri = refseq[pos - 2] + ref + refseq[pos]
                    tri = tri.upper()
                    pattern = tri + alt
                    if pattern in pattern_list:
                        print(f'{chr}\t{pos}\t{ref}\t{alt}\t{pattern}\t{sampleid}', file = out)
                        pattern_count.setdefault(sampleid, {})
                        pattern_count[sampleid].setdefault(pattern, 0)
                        pattern_count[sampleid][pattern] += 1
                    else:
                        tri_comp = ''.join(list(reversed(tri.translate(str.maketrans({'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'})))))
                        alt_comp = ''.join(list(reversed(alt.translate(str.maketrans({'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'})))))
                        pattern = tri_comp + alt_comp
                        if pattern in pattern_list:
                            print(f'{chr}\t{pos}\t{ref}\t{alt}\t{pattern}\t{sampleid}', file = out)
                            pattern_count.setdefault(sampleid, {})
                            pattern_count[sampleid].setdefault(pattern, 0)
                            pattern_count[sampleid][pattern] += 1
                        else:
                            print(f'ERROR!! unexpected pattern {chr}\t{pos}\t{ref}\t{alt}\t{pattern}\t{sampleid}')

    ##各パターンの個数を症例ごとにまとめる
    samplelist_unique = sorted(list(set(samplelist)))
    with open(output_count, 'w') as out:
        header_out = []
        for pattern in pattern_list:
            header_out.append(pattern)
        print('sampleid\t' + '\t'.join(header_out), file = out)
        for sampleid in samplelist_unique:
            line_out = []
            line_out.append(sampleid)
            for pattern in pattern_list:
                if pattern in pattern_count[sampleid]:
                    line_out.append(str(pattern_count[sampleid][pattern]))
                else:
                    line_out.append('0')
            print('\t'.join(line_out), file = out)

    ##各パターンの合計を算出
    output_total = f'{dir}/mutationsignature/count_total.txt'
    count_total = {}
    samplenum = 0
    pattern_label = []
    with open(output_total, 'w') as out:
        with open(output_count) as f:
            header, *lines = f.readlines()
            header_cols = header.strip().split('\t')
            print(header.strip(), file = out)
            for i in range(1, len(header_cols)):
                pattern_label.append(header_cols[i][0:3])
            for line in lines:
                samplenum += 1
                cols = line.strip().split('\t')
                for i in range(1, len(cols)):
                    count_total.setdefault(header_cols[i], 0)
                    count_total[header_cols[i]] += int(cols[i])
        line_out = []
        for i in range(1, len(header_cols)):
            line_out.append(str(count_total[header_cols[i]]))
        print('total', '\t'.join(line_out), sep = '\t', file = out)


    output_count = f'{dir}/mutationsignature/pattern_count.txt' #TMP

    category = ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G']
    colorlist = ['skyblue', 'black', 'red', 'silver', 'yellowgreen', 'pink']
    barcolorlist = []
    colordata = []
    colorlabel = []
    for i in range(0, 16):
        barcolorlist.append(colorlist[0])
        colordata.append('0')
        if i == 8:
            colorlabel.append(category[0])
        else:
            colorlabel.append('')
    for i in range(16, 32):
        barcolorlist.append(colorlist[1])
        colordata.append('1')
        if i == 24:
            colorlabel.append(category[1])
        else:
            colorlabel.append('')
    for i in range(32, 48):
        barcolorlist.append(colorlist[2])
        colordata.append('2')
        if i == 40:
            colorlabel.append(category[2])
        else:
            colorlabel.append('')
    for i in range(48, 64):
        barcolorlist.append(colorlist[3])
        colordata.append('3')
        if i == 56:
            colorlabel.append(category[3])
        else:
            colorlabel.append('')
    for i in range(64, 80):
        barcolorlist.append(colorlist[4])
        colordata.append('4')
        if i == 72:
            colorlabel.append(category[4])
        else:
            colorlabel.append('')
    for i in range(80, 96):
        barcolorlist.append(colorlist[5])
        colordata.append('5')
        if i == 88:
            colorlabel.append(category[5])
        else:
            colorlabel.append('')

    colordata_file = f'{dir}/mutationsignature/colorlabel.txt'
    with open(colordata_file, 'w') as out:
        print('\t'.join(colordata), file = out)


    pdf = PdfPages(f'{dir}/mutationsignature/mutationsignature.pdf')
    ##total countのplot作成
    for i in range(0, 1):
        fig = plt.figure(figsize = (15, 5))
        plt.subplots_adjust(left = 0.05, right = 0.95)
        gs = gridspec.GridSpec(19, 99)
        ax1 = fig.add_subplot(gs[1:19, 0:99])
        ax2 = fig.add_subplot(gs[0:1, 0:99])

        df = pd.read_csv(output_total, sep = '\t', header = 0, index_col = 'sampleid')
        #print(df.iloc[:, i])
        #ax1 = barplot_vertical_ms(ax1, df.iloc[:, i], barcolorlist, 'count')
        ax1 = barplot_vertical_ms(ax1, df, barcolorlist, pattern_label, 'count', i)

        df = pd.read_csv(colordata_file, sep = '\t', header = None)
        ax2 = heatmap_categorical_ms(fig, ax2, df, category, colorlist, colorlabel, [])

        pdf.savefig()
        plt.close()
        #plt.savefig(f'{dir}/mutationsignature/test.pdf')
        #plt.close()

    #pdf = PdfPages(f'{dir}/mutationsignature/mutationsignature_per_sample.pdf')
    ##個別のサンプルごとのプロット作成
    for i in range(0, samplenum):
        fig = plt.figure(figsize = (15, 5))
        plt.subplots_adjust(left = 0.05, right = 0.95)
        gs = gridspec.GridSpec(19, 99)
        ax1 = fig.add_subplot(gs[1:19, 0:99])
        ax2 = fig.add_subplot(gs[0:1, 0:99])

        df = pd.read_csv(output_count, sep = '\t', header = 0, index_col = 'sampleid')
        #print(df.iloc[:, i])
        #ax1 = barplot_vertical_ms(ax1, df.iloc[:, i], barcolorlist, 'count')
        ax1 = barplot_vertical_ms(ax1, df, barcolorlist, pattern_label, 'count', i)

        df = pd.read_csv(colordata_file, sep = '\t', header = None)
        ax2 = heatmap_categorical_ms(fig, ax2, df, category, colorlist, colorlabel, [])

        pdf.savefig()
        plt.close()
        #plt.savefig(f'{dir}/mutationsignature/test.pdf')
        #plt.close()

    pdf.close()

#mutsig('exome_including_synonymous')
#mutsig('exome_including_synonymous/period1')
mutsig('exome_including_synonymous/period2')
mutsig('exome_including_synonymous/period3')
