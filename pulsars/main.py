#!/usr/bin/env python3
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib as mpl
import numpy as np
import pandas as pd
import sys

limits=False
cull=False
rat=False
num=False
help=False
scatter=False
histogram=False
for rgs in sys.argv:
    match rgs:
        case 'help' | '-h':
            help=True
        case 'limit' | '-l':
            limits=True
        case 'cull' | '-c':
            cull=True
        case 'ratio' | '-r':
            rat=True
        case 'number' | '-n':
            num=True
        case 'scatter' | '-s':
            scatter=True
        case 'histogram' | '-hi':
            histogram=True

def flip360(row):
    if row['l']>200:
        return row['l'] - 360
    return row['l']

if help:
    print('help\t\t-h, display all the arguments for the script')
    print('cull\t\t-c, only use stars/clusters that are within 10 degrees')
    print('limit\t\t-l, impose the 10 degree limits')
    print('ratio\t\t-r, print out the ratio')
    print('number\t\t-n, prints out the number of clusters and pulsars')
    print('scatter\t\t-s, plot out the scatter plot')
    print('histogram\t-hi, plot the histogram')

else:
    clusters = pd.read_csv('gc_pulsar_num.csv')
    clusters['l'] = clusters.apply(flip360,axis=1)
    if num:
        print(f'total pulsars: {clusters["Num_pulsar"].sum()}')
        print(f'total clusters: {len(clusters)}')
    if cull:
        clusters = clusters.loc[(clusters['l']>-10) & (clusters['l']<10) & (clusters['b']>-10) & (clusters['b']<10)]
    if limits:
        plt.xlim(-10,10)
        plt.ylim(-10,10)
    if scatter:
        cmap = mpl.cm.get_cmap('rainbow', clusters['Num_pulsar'].max())
        plt.gca().invert_xaxis()
        huh = plt.scatter(clusters['l'], clusters['b'], c=clusters['Num_pulsar'], cmap=cmap)
        plt.colorbar(huh)
        plt.show()
    if rat:
        ratio = 10e10 / clusters['mass'].sum()
        print(f'ratio between mass of the bulge and mass of all clusters within 10 defgree box: {ratio}')
        estimate = ratio * clusters['Num_pulsar'].sum()
        print(f'number of pulsars if the concentration of pulsars is the same in the bulge vs the clusters: {estimate}')
    if num and cull:
        print(f'total number of pulsars within 10 degree box: {clusters["Num_pulsar"].sum()}')
        print(f'total clusters: {len(clusters)}')
        print(f'{clusters.loc[clusters["Num_pulsar"]<=1]}')
    if histogram:
        fig, ax=plt.subplots()
        fig.subplots_adjust(bottom=0.15)
        clusters.sort_values('Num_pulsar',inplace=True, ascending=False)
        ax.bar(clusters['Cluster Name'],clusters['Num_pulsar'],label='Outer galaxy GCs')
        criteria=np.sqrt(clusters['l']**2+clusters['b']**2)<10
        ax.bar(clusters.loc[criteria,'Cluster Name'],clusters.loc[criteria,'Num_pulsar'],color='red',label='Inner galaxy GCs')
        plt.ylabel('Number of pulsars hosted',fontsize=18)
        plt.legend(fontsize=15)
        plt.xticks(rotation=45,ha='right')
        plt.savefig('hist.png')
        plt.show()
