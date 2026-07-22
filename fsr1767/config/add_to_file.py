#!/usr/bin/env python3
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys

#s/60 + m/60 + h*15 ra
#s/60 + m/60 + deg  dec
def r_to_hms(bint):
    bint = (bint)/15
    h = int(bint // 1)
    m = int(((bint % 1) * 60) // 1)
    s = (((bint % 1) * 60) % 1) * 60
    return (h,m,s)

def d_to_hms(blint):
    sign = -1 if blint < 0 else 1
    bint = abs(blint)
    h = int(bint // 1)
    m = int(((bint % 1) * 60) // 1)
    s = (((bint % 1) * 60) % 1) * 60
    return (h*sign,m,s)

def ra_string_hms_conv(row):
    sting = row['Ra']
    sting = sting.split(':')
    return (((float(sting[2])/60+int(sting[1]))/60)+int(sting[0]))*15

def dec_string_hms_conv(row):
    sting = row['Dec']
    sting = sting.split(':')
    sign = -1 if int(sting[0])<0 else 1
    return (((float(sting[2])/60+int(sting[1]))/60)+abs(int(sting[0])))*sign

data = pd.read_csv("/home/smu/marceline/graph/fsr1767/FSR1767_gaia_.1.csv")
clusterpm = (-4,-7)
cluster = (352.6-360,-2.17)
# cluster_ra_dec = (((((43/60+35)/60)+17)*15), (-1*((28/60+21)/60+36)))
cluster_ra_dec = (264.52389, -36.54444)
# print(r_to_hms(cluster_ra_dec[0]))
# print(d_to_hms(cluster_ra_dec[1]))
pm_distance= np.sqrt((clusterpm[0] - data['pmra'])**2+(clusterpm[1] - data['pmdec'])**2) #pmra + pmdec
radial_distance= np.sqrt((data['ra']-cluster_ra_dec[0])**2+(data['dec']-cluster_ra_dec[1])**2) #ra + dec
new_criteria = (pm_distance<2.1)&(radial_distance<0.02)&(data['parallax']<0.4)&(data['imag']<16.5)
new_data = data.loc[new_criteria]
# print(len(new_data))
# new_data['source_id']
lines = []
i=0
for index, row in new_data.iterrows():
    rh, rm, rs = r_to_hms(row['ra'])
    dh, dm, ds = d_to_hms(row['dec'])
    lines.append(f'{row["source_id"]:.0f} {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 8 {row["phot_g_mean_mag"]} 0 giants')
    # print(lines[i])
    i+=1

# data = pd.read_csv("/home/smu/BDBS_Data/RRabc.dat", delimiter='\s+', names=['ID','I_intensity','V_intensity','per','per_err','bright_max','Iamp','R_21','phi_21','R_31','phi_31'])
# ras = pd.read_csv('/home/smu/BDBS_Data/ident.dat', delimiter='\s+', names=["ID","Subtype","Ra","Dec",'ogle_something','ogle_something2','different_id?','NSV','5numbers'])
# data = pd.merge(data, ras, on='ID', how='inner')
# data['ra'] = data.apply(ra_string_hms_conv, axis=1)
# data['dec'] = data.apply(dec_string_hms_conv, axis=1) 21653 22342 38428 38434

data = pd.read_csv('RRabc_gaia.csv')
rude = (data['ruwe'] < 1.2) # < 5
frac = data['ipd_frac_multi_peak'] < 5
within_field = (np.sqrt((cluster_ra_dec[0]-data['ra'])**2 + (cluster_ra_dec[1]-data['dec'])**2)<1.2)
criteria = (np.sqrt((cluster_ra_dec[0]-data['ra'])**2 + (cluster_ra_dec[1]-data['dec'])**2)<0.22)
anti_criteria = (np.sqrt((cluster_ra_dec[0]-data['ra'])**2 + (cluster_ra_dec[1]-data['dec'])**2)>=0.22)
new_data = data.loc[criteria & frac & rude]
# print(len(new_data))
for index, row in new_data.iterrows():
    rh, rm, rs = r_to_hms(row['ra'])
    dh, dm, ds = d_to_hms(row['dec'])
    lines.append(f'{row["source_id"]:.0f} {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 7 {row["phot_g_mean_mag"]} 0 RRL')
    # print(lines[i])
    i+=1
# print(new_data['star_id'])
# print(new_data['imag'])

criteria_pm = (np.sqrt((clusterpm[0]-data['pmra'])**2+(clusterpm[1]-data['pmdec'])**2)<2.1)
anti_criteria_pm = (np.sqrt((clusterpm[0]-data['pmra'])**2+(clusterpm[1]-data['pmdec'])**2)>=2.1)
new_data = data.loc[anti_criteria & criteria_pm & within_field & frac & rude]
# print(len(new_data))
for index, row in new_data.iterrows():
    rh, rm, rs = r_to_hms(row['ra'])
    dh, dm, ds = d_to_hms(row['dec'])
    lines.append(f'{row["source_id"]:.0f} {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 6 {row["phot_g_mean_mag"]} 0 RRL')
    print(lines[i])
    i+=1

new_data = data.loc[anti_criteria & anti_criteria_pm & within_field & rude & frac]
# print(len(new_data))
for index, row in new_data.iterrows():
    rh, rm, rs = r_to_hms(row['ra'])
    dh, dm, ds = d_to_hms(row['dec'])
    lines.append(f'{row["source_id"]:.0f} {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 4 {row["phot_g_mean_mag"]} 0 RRL')
    print(lines[i])
    i+=1
# rh,rm,rs = r_to_hms(263.9167110010186)
# dh,dm,ds = d_to_hms(-36.3381676241962)
# print(f'5962720418693759872 {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 9 18.656147 0 RRL')
# rh,rm,rs = r_to_hms(263.9092351943812)
# dh,dm,ds = d_to_hms(-36.35504122655058)
# print(f'5962720315656305792 {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} P 8 15.156219 0 RRL')

guides = pd.read_csv('/home/smu/marceline/graph/fsr1767/FSR1767_gaia_ext.csv')
guides.drop_duplicates()
grude = (guides['ruwe'] < 1.2) # < 5
gfrac = guides['ipd_frac_multi_peak'] < 5
guides = guides.loc[(guides['imag'] > 12.75) & (guides['imag'] < 13.25) & grude & gfrac & (guides['gmag_err'] > 0.001) & (guides['gmag_err'] < 0.003)]
# print(len(guides))
for index, row in guides.iterrows():
    rh, rm, rs = r_to_hms(row['ra'])
    dh, dm, ds = d_to_hms(row['dec'])
    lines.append(f'{row["source_id"]:.0f} {rh} {rm} {rs:05.2f} {dh} {dm} {ds:05.2f} F 5 {row["phot_g_mean_mag"]} 0 guide')
    # print(lines[i])
    i+=1

# data2 = pd.read_csv('/home/smu/marceline/graph/fsr1767/bdbs_rc_gaia_journal.csv')
# data2 = data2.loc[np.sqrt((data2['ra']-cluster_ra_dec[0])**2+(data2['dec']-cluster_ra_dec[1])**2) < 1]
# print(len(data2))
