#!/usr/bin/env python3
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

cluster_rv = -49.83
rv_radius = 23

fig, ax = plt.subplots()

matched = pd.read_csv("/home/smu/marceline/graph/N6569_26/metal_redening.csv", index_col=None)
sim = pd.read_csv('/home/smu/marceline/graph/N6569_26/NGC6569_-200.0million_particle_data_2.csv', index_col=None)
good_matched = matched.loc[abs(matched['rv']-cluster_rv)<rv_radius]

cluster = (273.411667 , -31.826889)
distance_from_gc = (np.sqrt((cluster[0]-matched['ra_2'])**2 + (cluster[1]-matched['dec_2'])**2))
distance_from_gc_g = (np.sqrt((cluster[0]-good_matched['ra_2'])**2 + (cluster[1]-good_matched['dec_2'])**2))

# good_matched = good_matched.loc[distance_from_gc_g < 0.25]
# distance_from_gc_g = (np.sqrt((cluster[0]-good_matched['ra_2'])**2 + (cluster[1]-good_matched['dec_2'])**2))

matched['dist'] = 10**((matched['Imag'] - (-1.292*np.log10(matched['per'])+0.196*(-0.8)+0.197) - (matched['Ejmk2m']*3.67) + 5)/5)
good_matched['dist'] = 10**((good_matched['Imag'] - (-1.292*np.log10(good_matched['per'])+0.196*(-0.8)+0.197) - (good_matched['Ejmk2m']*3.67) + 5)/5)
# matched['dist'] = 10**((matched['Vmag'] - (-0.582*np.log10(matched['per'])+0.224*(-0.8)+0.89) - (3.89*matched['Ejmk2m']) + 5)/5)
# good_matched['dist'] = 10**((good_matched['Vmag'] - (-0.582*np.log10(good_matched['per'])+0.224*(-0.8)+0.89) - (3.89*good_matched['Ejmk2m']) + 5)/5)
# print(matched[['ID','dist']])total_particles = 5000

total_particles = 5000
sim = pd.read_csv('/home/smu/marceline/graph/N6569_26/NGC6569_-200.0million_particle_data.csv')
# sim = sim.loc[(sim['ra']<=275) & (sim['ra']>=272) & (sim['dec']<=-30.4) & (sim['dec']>=-33.4)]
sim = sim.loc[(np.sqrt((cluster[0]-sim['ra'])**2 + (cluster[1]-sim['dec'])**2)) < 1.2]
sim['dist_sun'] = sim['dist_sun'] * 1000
distance_from_gc_s = (np.sqrt((cluster[0]-sim['ra'])**2 + (cluster[1]-sim['dec'])**2))
graph_limit = 1.45

plot_range = [[cluster[0]-graph_limit,cluster[0]+graph_limit], [cluster[1]-graph_limit,cluster[1]+graph_limit]]
density_bins=40
H, xedges, yedges = np.histogram2d(
distance_from_gc_s,sim["dist_sun"],
bins=density_bins)#, range=plot_range )

H_percent = (H / total_particles) * 100

im = ax.imshow(H_percent.T, origin='lower',
               extent=(xedges[0], xedges[-1], yedges[0], yedges[-1]),
               cmap='Greys',
               aspect='auto',
               alpha=1,
               interpolation='nearest',
               zorder=0.5)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cb.set_label("Percentage of Total Particles per Bin (%)")

# ax.plot(distance_from_gc_s, sim['dist_sun'], linestyle='none', marker='o', c='black')
ax.plot(distance_from_gc, matched['dist'], linestyle='none', marker='^', c='black', ms=8)
ax.plot(distance_from_gc, matched['dist'], linestyle='none', marker='^',c='white', ms=6)
ax.plot(distance_from_gc_g, good_matched['dist'], linestyle='none', marker='^', c='black', ms=8)
ax.plot(distance_from_gc_g, good_matched['dist'], linestyle='none', marker='^', c='red', ms=6)
ax.set_xlabel('Distance from GC')
ax.set_ylabel('Distance from the sun')
plt.show()

def if180(row):
    if row['l_2'] > 180:
        return row['l_2'] - 360
    return row['l_2']

# matched['l_2'] = matched.apply(if180, axis=1)
# matched[['l_2','b_2']].to_csv('to_extinct.csv')
# matched.to_csv('to_extinct.csv')
llr_inside = pd.read_csv('/home/smu/marceline/graph/N6569_26/table_cluster.csv', index_col=None)
llr_candidates = pd.read_csv('/home/smu/marceline/graph/N6569_26/table_extratidal.csv', index_col=None)
llr_field = pd.read_csv('/home/smu/marceline/graph/N6569_26/table_field.csv', index_col=None)
inside = (np.sqrt((cluster[0]-good_matched['ra_2'])**2 + (cluster[1]-good_matched['dec_2'])**2))<0.25
print('cluster:')
print(good_matched.loc[inside, ['ID','dist']])
print('candidate:')
print(good_matched.loc[~inside, ['ID','dist']])
print('else:')
inside = (np.sqrt((cluster[0]-matched['ra_2'])**2 + (cluster[1]-matched['dec_2'])**2))<0.25
print(matched.loc[~inside, ['ID','dist']])
# print(matched[['ID','dist']])
