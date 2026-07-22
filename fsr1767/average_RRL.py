#!/usr/bin/env python3
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys

stars = pd.read_csv("/home/smu/marceline/graph/fsr1767/good_specta_fsr1767.csv")

regen=False
every=False
noisy=False
for rgs in sys.argv:
    match rgs:
        case "all":
            every=True
        case "verbose":
            noisy=True

def custom(row):
    tot = 0
    sum = 0
    for i in range(4):
        if abs(row['rv'+str(i+1)]) < 800:
            tot += 1
            sum += row['rv'+str(i+1)]
    if tot == 0:
        if noisy:
            print("\x1b[0;31mfailed:\x1b[0m "+row['ogle_id_vsys'])
        return 999999
    if noisy:
        print("\x1b[0;32msucceeded:\x1b[0m "+row['ogle_id_vsys'])
    return sum/tot # also find standard deviation of the individual rv1 etc to this mean

def custom1(row):
    sum = 0
    tot = 0
    for i in range(4):
        if abs(row['rv'+str(i+1)]) < 800:
            tot += 1
            sum += (row["rv"+str(i+1)] - row["avg_rv"])**2
    return sum/tot # the true standard deviation is the square root of this but where we will be using this it would need to be squared so we're just leaving it


stars["avg_rv"] = stars.apply(custom, axis=1)
stars = stars.loc[abs(stars['avg_rv'])<800]
stars['std'] = stars.apply(custom1, axis=1)

def custom2(row):
    sum = 0
    for i in range(4):
        if abs(row['rv'+str(i+1)]) < 800:
            sum += row['erv'+str(i+1)]**2
    value = np.sqrt(row['std'] + sum)
    if abs(value) > 20:
        if noisy:
            print("\x1b[0;31mfailed:\x1b[0m "+row['ogle_id_vsys'])
    return value

def remove_nine_m(row):
    if row['M0_2017'] == -9999.99:
        return row['M0']
    return row['M0_2017']

def remove_nine_p(row):
    if row['per_2017'] == -9999.99:
        return row['per']
    return row['per_2017']

stars["total_erv"] = stars.apply(custom2, axis=1)
stars = stars.loc[(abs(stars['total_erv'])<20)]
stars['M0_2017'] = stars.apply(remove_nine_m, axis=1)
stars['per_2017'] = stars.apply(remove_nine_p, axis=1)
stars.to_csv(f"/home/smu/marceline/graph/fsr1767/closest80/closest_RR_FSR1767_with_avg.csv")
