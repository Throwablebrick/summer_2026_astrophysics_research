#!/usr/bin/env python3
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

debris25 = pd.read_csv('/home/smu/marceline/AGAMA-Toolkit/particle_data/NGC6569_-25.0million_particle_data.csv')
debris50 = pd.read_csv('/home/smu/marceline/AGAMA-Toolkit/particle_data/NGC6569_-50.0million_particle_data.csv')

fig, ax = plt.subplots(2)

ax[0].plot(debris25['ra'], debris25['dec'], 'o', ms=2, label='25')
ax[0].legend()
ax[1].plot(debris50['ra'], debris50['dec'], 'o', ms=2, label='50')
ax[1].legend()
plt.show()
