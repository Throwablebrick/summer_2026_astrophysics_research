#!/usr/bin/env python3
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys
import average_RRL as hmmm

every=False
noisy=False
new = False
bar = False
numbs = [False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False]
help=False
for rgs in sys.argv:
    match rgs:
        case 'all':
            every=True
        case 'verbose':
            noisy=True
        case '1':
            numbs[0] = True
        case '2':
            numbs[1] = True
        case '3':
            numbs[2] = True
        case '4':
            numbs[3] = True
        case '5':
            numbs[4] = True
        case '6':
            numbs[5] = True
        case '7':
            numbs[6] = True
        case '8':
            numbs[7] = True
        case '9':
            numbs[8] = True
        case '10':
            numbs[9] = True
        case '11':
            numbs[10]= True
        case '12':
            numbs[11]= True
        case 'new':
            new = True
        case 'bar':
            bar = True
        case 'help' | 'h' | '-h':
            help=True

data = pd.read_csv("FSR1767_gaia_.1.csv")
fsr_ext = pd.read_csv("FSR1767_gaia_ext.csv")
llr = pd.read_csv('RRL_bul.csv')
good_rv = pd.read_csv('FSR1767_goodrv.csv')
matched = pd.read_csv('batched_real.csv')
special6 = pd.read_csv('special6.csv')
if new:
    llr = pd.read_csv('regen_ppt_figs.csv')
    matched = pd.read_csv('new_matched.csv')

clusterpm = (-4,-7)
ra_up = clusterpm[0]+2
ra_low = clusterpm[0]-2
dec_up = clusterpm[1]+2
dec_low = clusterpm[1]-2
within_degrees = 0.2
within_degreesRR = 1
within_pm = 2.1
cluster = (352.6-360,-2.17)
#s/60 + m/60 + h*15 ra
#s/60 + m/60 + deg  dec
cluster_ra_dec = ((((43/60+35)/60)+17)*15, -1*((28/60+21)/60+36))
#print(cluster_ra_dec)

criteria = (np.sqrt((clusterpm[0]-data['pmra'])**2+(clusterpm[1]-data['pmdec'])**2)<within_pm) & (data['parallax'] < 0.4)
criteria_pm = (np.sqrt((clusterpm[0]-matched['pmra_1'])**2+(clusterpm[1]-matched['pmdec_1'])**2)<3)
llr_criteria = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<within_degrees)
llr_one = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<within_degrees)
llr_two = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<0.4) & (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)>=within_degrees)
llr_three = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<0.6) & (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)>=0.4)
llr_four = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<0.8) & (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)>=0.6)
llr_five = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)<1) & (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2)>=0.8)
llr_1 = llr.loc[llr_one]
llr_2 = llr.loc[llr_two]
llr_3 = llr.loc[llr_three]
llr_4 = llr.loc[llr_four]
llr_5 = llr.loc[llr_five]
llr_criteria_matched = (np.sqrt((cluster[0]-(matched['l_1']-360))**2 + (cluster[1]-matched['b_1'])**2)<within_degreesRR)
llr_criteria_pm = (np.sqrt((clusterpm[0]-llr['pmra'])**2+(clusterpm[1]-llr['pmdec'])**2)<within_pm)

pm_distance= np.sqrt((clusterpm[0] - data['pmra'])**2+(clusterpm[1] - data['pmdec'])**2) #pmra + pmdec
radial_distance= np.sqrt((data['ra']-cluster_ra_dec[0])**2+(data['dec']-cluster_ra_dec[1])**2) #ra + dec
new_criteria = (pm_distance<within_pm)&(radial_distance<0.02)&(data['parallax']<0.4)
within = (np.sqrt((cluster[0]-data['l'])**2 + (cluster[1]-data['b'])**2)<0.5)
llr_selected = llr.loc[llr_criteria]
llr_pm = llr_selected.loc[llr_criteria_pm]
print(llr_pm)
matched_selected = matched.loc[criteria_pm]
matched_within = matched.loc[llr_criteria_matched]
# print(len(llr.loc[criteria]))
# print(len(llr.loc[criteria]))

if new:
    llr["avg_rv"] = llr.apply(hmmm.custom, axis=1)
    llr = llr.loc[abs(llr['avg_rv'])<200]
    llr['std'] = llr.apply(hmmm.custom1, axis=1)
    llr["total_erv"] = llr.apply(hmmm.custom2, axis=1)

distance_from_gc = (np.sqrt((cluster[0]-llr['l'])**2 + (cluster[1]-llr['b'])**2))
distance_from_gc_selected = (np.sqrt((cluster[0]-llr_selected['l'])**2 + (cluster[1]-llr_selected['b'])**2))
distance_from_gc_pm = (np.sqrt((cluster[0]-llr_pm['l'])**2 + (cluster[1]-llr_pm['b'])**2))
distance_from_gc_good_rv = (np.sqrt((cluster[0]-(good_rv['l']-360))**2 + (cluster[1]-good_rv['b'])**2))

gmag = data.loc[new_criteria, 'gmag']
imag = data.loc[new_criteria, 'imag']
Ag = data.loc[new_criteria, 'Ag']
Ai = data.loc[new_criteria, 'Ai']

gmag_full = data['gmag']
imag_full = data['imag']
Ag_full = data['Ag']
Ai_full = data['Ai']

gmag_pm = matched.loc[criteria_pm, 'gmag']
imag_pm = matched.loc[criteria_pm, 'imag']
Ag_pm = matched.loc[criteria_pm, 'Ag']
Ai_pm = matched.loc[criteria_pm, 'Ai']

gmag_llr_within = matched_within['gmag']
imag_llr_within = matched_within['imag']
Ag_llr_within = matched_within['Ag']
Ai_llr_within = matched_within['Ai']

gmag_matched = matched.loc[criteria, 'gmag']
imag_matched = matched.loc[criteria, 'imag']
Ag_matched = matched.loc[criteria, 'Ag']
Ai_matched = matched.loc[criteria, 'Ai']

howFar = (np.sqrt((cluster[0]-llr_selected['l'])**2 + (cluster[1]-llr_selected['b'])**2))<within_degrees
thisFar = llr_selected.loc[howFar]
thisFar['far'] = (np.sqrt((cluster[0]-thisFar['l'])**2 + (cluster[1]-thisFar['b'])**2))
thisFar.sort_values('far',inplace=True)
newlist = thisFar.loc[thisFar['far']<0.2, "ogle_id_vsys"]
# newlist.to_csv('closest_6_lyrae.csv')
# print(newlist)

#1
if help:
    pass
if numbs[0] or every:
    plt.title('Gaia data')
    plt.xlabel(r'$\mu_\alpha$')
    plt.ylabel(r'$\mu_\delta$')
    plt.xlim((-15,10))
    plt.ylim((-15,10))
    plt.scatter(data['pmra'], data['pmdec'], s=5, label='all stars')
    plt.scatter(data.loc[criteria, 'pmra'], data.loc[criteria, 'pmdec'], s=5, c='orange', label='within pm')
    plt.scatter(llr_selected['pmra'], llr_selected['pmdec'], s=50,c='slategrey', label='RRL within 0.2° l and b')
    plt.scatter(llr_pm['pmra'], llr_pm['pmdec'], s=50,c='r', label='within 0.2° and close pm')
    plt.legend()
    plt.savefig('images/gaia_pm.png')
    plt.show()
#2
if numbs[1] or every:
    plt.title('CMD')
    plt.xlabel(r'(g-i)$_0$')
    plt.ylabel(r'i$_0$')
    plt.gca().invert_yaxis()
    plt.xlim((-2,5))
    plt.ylim((18,9))
    plt.scatter((gmag_full - Ag_full)-(imag_full - Ai_full),(imag_full - Ai_full),s=5, label='all stars')
    plt.scatter((gmag - Ag)-(imag - Ai),(imag - Ai),s=20,c='orange', label='within pm')
    plt.legend()
    plt.savefig('images/base_cmd.png')
    plt.show()
#3
if numbs[2] or every:
    plt.title('distance from gc vs rv')
    plt.xlabel('distance from gc')
    plt.ylabel('radial velocity')
    if not(new):
        plt.xlim((0.0,0.5))
        plt.ylim((-100.0,100.0))
    else:
        plt.ylim(-250,250.0)
    if bar and new:
        plt.errorbar(distance_from_gc, llr['vsys_new'],llr['total_erv'],linestyle='none',c='blue',linewidth=2.0)
    plt.scatter(distance_from_gc, llr['vsys_new'],s=150,marker='*', label='all RRL stars')
    plt.scatter(distance_from_gc_selected, llr_selected['vsys_new'],s=150,c='slategrey',marker='*', label='RRL within radius')
    plt.scatter(distance_from_gc_pm, llr_pm['vsys_new'],s=150,c='r',marker='*', label='RRL within pm')
    plt.scatter(distance_from_gc_good_rv, good_rv['rv'],s=150,c='g',marker='*', label='2026 study')
    plt.legend()
    if new:
        plt.savefig('images/dist_rv_new.png')
    else:
        plt.savefig('images/dist_rv.png')
    plt.show()
#4
if numbs[3] or every:
    plt.title('distance from gc vs pmra')
    plt.xlabel('distance from gc')
    plt.ylabel(r'$\mu_\alpha$')
    plt.xlim((0.0,0.5))
    plt.ylim((-15,7))
    plt.scatter(distance_from_gc, llr['pmra'],s=150,marker='*', label='all RRL stars')
    plt.scatter(distance_from_gc_selected, llr_selected['pmra'],s=150,c='slategrey',marker='*', label='RRL within radius')
    plt.scatter(distance_from_gc_pm, llr_pm['pmra'],s=150,c='r',marker='*', label='RRL within pm')
    plt.scatter(distance_from_gc_good_rv, good_rv['pmra'],s=150,c='g',marker='*', label='2026 study')
    plt.legend()
    plt.savefig('images/dist_pmra.png')
    plt.show()
#5
if numbs[4] or every:
    plt.title('distance from gc vs pmdec')
    plt.xlabel('distance from gc')
    plt.ylabel(r'$\mu_\delta$')
    plt.xlim((0.0,0.5))
    plt.ylim((-20,5))
    plt.scatter(distance_from_gc, llr['pmdec'],s=150,marker='*', label='all RRL stars')
    plt.scatter(distance_from_gc_selected, llr_selected['pmdec'],s=150,c='slategrey',marker='*', label='RRL within radius')
    plt.scatter(distance_from_gc_pm, llr_pm['pmdec'],s=150,c='r',marker='*', label='RRL within pm')
    plt.scatter(distance_from_gc_good_rv, good_rv['pmdec'],s=150,c='g',marker='*', label='2026 study')
    plt.legend()
    plt.savefig('images/dist_pmdec.png')
    plt.show()
#6
if numbs[5] or every:
    plt.title('distance from gc vs distance from the sun')
    plt.xlabel('distance from gc')
    plt.ylabel('distance from the sun')
    plt.xlim((0.0,0.5))
    plt.ylim((2000,15000))
    plt.errorbar(distance_from_gc, llr['dist'],llr['edist'],linestyle='none',c='blue',linewidth=2.0)
    plt.scatter(distance_from_gc, llr['dist'],s=50,c='blue',marker='*', label='all RRL stars')
    plt.errorbar(distance_from_gc_selected, llr_selected['dist'],llr_selected['edist'],linestyle='none',c='slategrey',linewidth=2.0)
    plt.scatter(distance_from_gc_selected, llr_selected['dist'],s=50,c='slategrey',marker='*', label='RRL within radius')
    plt.errorbar(distance_from_gc_pm, llr_pm['dist'],llr_pm['edist'],linestyle='none',c='r',linewidth=2.0)
    plt.scatter(distance_from_gc_pm, llr_pm['dist'],s=50,c='r',marker='*', label='RRL within pm')
    plt.legend()
    plt.savefig('images/dist_dist.png')
    plt.show()
    #dist edist
#7
if numbs[6] or every:
    plt.title('RRL within 1° and 0.2°')
    plt.xlabel('rv')
    plt.ylabel('')
    if not new:
        plt.hist(llr_1['vsys_new'], bins=25, color='b', label='RRL stars 1°')
    plt.hist(llr_selected['vsys_new'], bins=25, color='slategrey', label='RRL stars 0.2°')
    plt.legend()
    plt.savefig('images/hist.png')
    plt.show()
#8
if numbs[7] or every:
    isochrone = pd.read_csv('FEHm120/11000z0019750y250P04O1D1E1.isc_decam', delimiter='\s+', skiprows=8, names=['mass_i','mass_f','log_num','log_temp','u','g','r','i','z','y'])
    distance_modulus = 5.0*np.log10(10600)-5.0
    fudge_factor = -0.3
    gmi_isochrone = isochrone['g'] - isochrone['i'] - fudge_factor
    i_isochrone = isochrone['i'] + distance_modulus
    isochrone_bulge = pd.read_csv('FEHm120/11000z0242700y279P04O1D1E1.isc_decam', delimiter='\s+', skiprows=8, names=['mass_i','mass_f','log_num','log_temp','u','g','r','i','z','y'])
    distance_modulus_bulge = 5.0*np.log10(9000)-5.0
    fudge_factor_bulge = 0
    gmi_isochrone_bulge = isochrone_bulge['g'] - isochrone_bulge['i'] - fudge_factor_bulge
    i_isochrone_bulge = isochrone_bulge['i'] + distance_modulus_bulge
    plt.title('CMD')
    plt.xlabel(r'(g-i)$_0$', fontsize=15)
    plt.ylabel(r'i$_0$', fontsize=15)
    plt.gca().invert_yaxis()
    plt.ylim((18,12))
    plt.xlim((-1,5))
    plt.scatter((gmag_full - Ag_full)-(imag_full - Ai_full),(imag_full - Ai_full),s=0.3, label='all stars')
    plt.scatter((gmag - Ag)-(imag - Ai),(imag - Ai),s=15, c='turquoise', label='giants within 0.02°')
    if not new:
        plt.scatter((gmag_llr_within - Ag_llr_within)-(imag_llr_within - Ai_llr_within),(imag_llr_within - Ai_llr_within),s=35, marker='*',c='r', label='RRL within 1°')
    plt.scatter((gmag_pm - Ag_pm)-(imag_pm - Ai_pm),(imag_pm - Ai_pm),s=100,c='orange', label='RRL within pm', marker='*')
    plt.plot(gmi_isochrone,i_isochrone,c='darkviolet', label='isochrone FSR 1767')
    plt.plot(gmi_isochrone_bulge,i_isochrone_bulge,c='black', label='isochrone bulge')
    plt.legend()
    plt.savefig('images/CMD2.png')
    plt.show()
if numbs[8] or every:
    plt.title('RRL within rings')
    plt.xlabel('rv (km/s)')
    if not new:
        mean = llr_5['vsys_new'].mean()
        stand = llr_5['vsys_new'].std()
        plt.hist(llr_5['vsys_new'], bins=5, color='indigo', label=f'1° <RV>={mean:.1f} σ={stand:.1f}')
        if (len(sys.argv)>=3 and sys.argv[2]=='ind'):
            plt.show()
        mean = llr_4['vsys_new'].mean()
        stand = llr_4['vsys_new'].std()
        plt.hist(llr_4['vsys_new'], bins=5, color='b', label=f'0.8° <RV>={mean:.5f} σ={stand:.1f}')
        if (len(sys.argv)>=3 and sys.argv[2]=='ind'):
            plt.show()
    mean = llr_3['vsys_new'].mean()
    stand = llr_3['vsys_new'].std()
    plt.hist(llr_3['vsys_new'], bins=10, color='g', label=f'0.6° <RV>={mean:.1f} σ={stand:.1f}')
    if (len(sys.argv)>=3 and sys.argv[2]=='ind'):
        plt.show()
    mean = llr_2['vsys_new'].mean()
    stand = llr_2['vsys_new'].std()
    plt.hist(llr_2['vsys_new'], bins=10, color='orange', label=f'0.4° <RV>={mean:.1f} σ={stand:.1f}')
    if (len(sys.argv)>=3 and sys.argv[2]=='ind'):
        plt.show()
    mean = llr_selected['vsys_new'].mean()
    stand = llr_selected['vsys_new'].std()
    plt.hist(llr_selected['vsys_new'], bins=5, color='r', label=f'0.2° <RV>={mean:.1f} σ={stand:.1f}')
    plt.legend(loc="upper right", fontsize=10)
    plt.savefig('images/hist_rings.png')
    plt.show()
if numbs[9] and new or every:
    isochrone = pd.read_csv('FEHm120/dartmouth.iso', delimiter='\s+', skiprows=9, names=['something','mass_i','mass_f','log_num','log_temp','u','g','r','i','z','y'])
    distance_modulus = 5.0*np.log10(9000)-5.0
    fudge_factor = 0
    gmi_isochrone = isochrone['g'] - isochrone['i'] - fudge_factor
    i_isochrone = isochrone['i'] + distance_modulus
    isochrone_bulge = pd.read_csv('FEHm120/bulge.isc_decam', delimiter='\s+', skiprows=8, names=['mass_i','mass_f','log_num','log_temp','u','g','r','i','z','y'])
    distance_modulus_bulge = 5.0*np.log10(8200)-5.0
    fudge_factor_bulge = 0
    gmi_isochrone_bulge = isochrone_bulge['g'] - isochrone_bulge['i'] - fudge_factor_bulge
    i_isochrone_bulge = isochrone_bulge['i'] + distance_modulus_bulge
    plt.title('CMD')
    plt.xlabel(r'(g-i)$_0$', fontsize=15)
    plt.ylabel(r'i$_0$', fontsize=15)
    plt.gca().invert_yaxis()
    plt.ylim((18,12))
    plt.xlim((-1,5))
    plt.scatter((gmag_full - Ag_full)-(imag_full - Ai_full),(imag_full - Ai_full),s=0.3, label='all stars')
    plt.scatter((gmag - Ag)-(imag - Ai),(imag - Ai),s=15, c='turquoise', label='giants within 0.02°')
    plt.scatter((special6['gmag'] - special6['Ag'])-(special6['imag'] - special6['Ai']),(special6['imag'] - special6['Ai']),s=35, c='r', label='3/6 of 6 closest')
    plt.scatter((good_rv['gmag'] - good_rv['Ag'])-(good_rv['imag'] - good_rv['Ai']),(good_rv['imag'] - good_rv['Ai']),s=35, c='green', label='2026 study')
    plt.plot(gmi_isochrone,i_isochrone,c='darkviolet', label='isochrone FSR 1767')
    plt.plot(gmi_isochrone_bulge,i_isochrone_bulge,c='black', label='isochrone bulge')
    plt.legend()
    plt.savefig('images/CMD3.png')
    plt.show()
if numbs[10] or every:
    plt.title('distance from gc vs feh')
    plt.xlabel('distance from gc')
    plt.ylabel('feh')
    plt.scatter(distance_from_gc, llr['feh'],s=50,c='blue',marker='*', label='all RRL stars')
    plt.scatter(distance_from_gc_pm, llr_pm['feh'],s=50,c='r',marker='*', label='RRL stars within pm')
    plt.legend()
    plt.savefig('images/dist_feh.png')
    plt.show()
if numbs[11] or every:
    plt.title('CMD')
    plt.xlabel(r'(g-i)', fontsize=15)
    plt.ylabel(r'i', fontsize=15)
    plt.gca().invert_yaxis()
    plt.ylim((20.5,12))
    plt.xlim((1,7))
    plt.scatter((gmag_full)-(imag_full),(imag_full),s=0.3, label='all stars')
    plt.scatter((gmag)-(imag),(imag),s=15, c='turquoise', label='giants within 0.02°')
    plt.scatter((special6['gmag'])-(special6['imag']),(special6['imag']),s=35, c='r', label='3/6 of 6 closest')
    plt.scatter((good_rv['gmag'])-(good_rv['imag']),(good_rv['imag']),s=35, c='green', label='2026 study')
    plt.legend()
    plt.savefig('images/CMD4.png')
    plt.show()
