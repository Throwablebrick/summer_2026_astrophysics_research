#!/usr/bin/env python3
from astropy.io import ascii
from scipy.optimize import minimize
from scipy import interpolate
from pathlib import Path

import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib import gridspec

plt.rcParams['savefig.facecolor'] = 'white'
every=False
regen=False
noisy=False
for rgs in sys.argv:
    match rgs:
        case "all":
            every=True
        case "regen":
            regen=True
        case "verbose":
            noisy=True

dafr = pd.read_csv('/home/smu/marceline/graph/fsr1767/closest80/closest_RR_FSR1767_with_avg.csv')
if regen or all:

    # Create output directory
    os.makedirs("ogle_files", exist_ok=True)

    # Split by unique ogle_id_vsys
    for ogle_id, group in dafr.groupby("ogle_id_vsys"):
        outfile = os.path.join("ogle_files", f"{ogle_id}_rv3.csv")
        group.to_csv(outfile, index=False)

        if noisy:
            print(f"Wrote {len(group)} rows to {outfile}")

# Fourier function, Eq. 8 in the paper
def function_fourier_fit(a, t):
    
    ret = a[0] + a[1]*np.sin(2*np.pi*(t)) + a[2]*np.cos(2*np.pi*(t))
    i = 0

    for deg in range(3, len(a),2):
        i+=1
        ret += a[deg]*np.sin(2*(i+1)*np.pi*(t)) + a[deg+1]*np.cos(2*(i+1)*np.pi*(t))

    return ret


# Log-normal distribution
def ln_normal(dy, std):
    return -0.5 * (dy)**2 / std**2 - 0.5*np.log(2*np.pi) - np.log(std)


# ## Amplitude scaling relation

# In[56]:


# Equation 8 in the paper
scaling_relation_RRab = np.array([53, -152, 163])     

# Equation 10 in the paper
covariance_matrix_scaling_relation_RRab = np.array([[ 276., -471., 184.], 
                                                    [-471., 826., -333.], 
                                                    [ 184., -333., 142.]])


# ## Template and scatter in template

# In[71]:


# Table 3 in the paper

## RR Lyrae stars with periods < 0.55 days
template_fourier_rrab1 = np.array([0.0000, -0.2846, -0.2663, 
                                   -0.0424, -0.1558, 0.0231, 
                                   -0.0917, 0.0350, -0.0277, 
                                   0.0306, 0.0088])

## RR Lyrae stars with periods > 0.55 days && periods <0.7 days
template_fourier_rrab2 = np.array([0.0000, -0.3138, -0.3384, 
                                   -0.0513, -0.1276, 0.0192, 
                                   -0.0676, 0.0304, -0.0313, 
                                   0.0139, 0.0109]) 

## RR Lyrae stars with periods > 0.7 days
template_fourier_rrab3 = np.array([0.0000, -0.3160, -0.3079, 
                                   -0.0786, -0.1341, 0.0213, 
                                   -0.0809, 0.0354, -0.0464, 
                                   0.0415, 0.0051]) 

# Table B4, first column in the paper
phase_for_scatter_in_template = np.array([0.000, 0.025, 0.075, 0.125, 
                                          0.175, 0.225, 0.275, 0.325, 
                                          0.375, 0.425, 0.475, 0.525, 
                                          0.575, 0.625, 0.675, 0.725, 
                                          0.775, 0.825, 0.875, 0.925, 
                                          0.975, 1.000])  

# Table B4, second column in the paper
scatter_in_template_rrab1 = np.array([0.010, 0.010, 0.004, 0.000, 0.000, 
                                      0.020, 0.022, 0.047, 0.056, 0.017, 
                                      0.033, 0.025, 0.000, 0.023, 0.006, 
                                      0.025, 0.050, 0.038, 0.003, 0.028, 
                                      0.058, 0.058])

scatter_in_template_rrab2 = np.array([0.080, 0.080, 0.092, 0.059, 
                                      0.080, 0.053, 0.068, 0.075, 
                                      0.070, 0.075, 0.059, 0.058, 
                                      0.080, 0.070, 0.064, 0.139, 
                                      0.115, 0.094, 0.141, 0.257, 
                                      0.065, 0.065])     

scatter_in_template_rrab3 = np.array([0.015, 0.015, 0.000, 0.021, 
                                      0.000, 0.035, 0.006, 0.096, 
                                      0.048, 0.000, 0.057, 0.009, 
                                      0.065, 0.049, 0.055, 0.023, 
                                      0.129, 0.000, 0.197, 0.009, 
                                      0.043, 0.043])      




# Spline function that interpolates the discrete scatter along the pulsation phase
f_spline_err_rrab1 = interpolate.interp1d(phase_for_scatter_in_template, scatter_in_template_rrab1, kind='linear')
f_spline_err_rrab2 = interpolate.interp1d(phase_for_scatter_in_template, scatter_in_template_rrab2, kind='linear')
f_spline_err_rrab3 = interpolate.interp1d(phase_for_scatter_in_template, scatter_in_template_rrab3, kind='linear')

def systematic_velocity_determ(param, HJD, measured_velocity, uncertainty_measured_velocity, 
                               P, M0, Alos, eAlos, template_fourier, f_spline_err):
    
    vsys = param

    # Equation 13 in paper
    phase_star = np.mod(HJD - M0, P) / P
    
    
    # Equation 11 in paper
    model_velocity = function_fourier_fit(template_fourier, phase_star)*Alos + vsys

    # Equation 12 in paper
    evel_fin = np.sqrt(uncertainty_measured_velocity**2 
                       + (f_spline_err(phase_star)*Alos)**2 
                       + (function_fourier_fit(template_fourier,phase_star)*eAlos)**2 )

    # Equation 10 in paper
    result = ln_normal(measured_velocity - model_velocity, evel_fin) 

    
    return np.nansum(result[np.isfinite(result)])


# Possibility for including some priors
def prior(param):
    
    vsys, deltaM0 = param
    
    if abs(deltaM0) < 0.2 : 
        return ln_normal(deltaM0, 0.05) 

    else: 
        return -np.inf

#    
def LOG_probability(param, HJD, measured_velocity, uncertainty_measured_velocity, P, M0, Alos, eAlos, 
                    template_fourier, f_spline_err):
    
    lp = 0.0#prior(param)
    
    rety = systematic_velocity_determ(param, HJD, measured_velocity, 
                                      uncertainty_measured_velocity, 
                                      P, M0, Alos, eAlos, template_fourier, 
                                      f_spline_err) 

    return lp + rety


def LOG_minus(param, HJD, measured_velocity, uncertainty_measured_velocity, P, M0, Alos, eAlos, template_fourier, f_spline_err):
    return -LOG_probability(param, HJD, measured_velocity, uncertainty_measured_velocity, P, M0, Alos, eAlos, template_fourier, f_spline_err)



# In[59]:

fig, axs=plt.subplots(3,2)
fig.set_figwidth(15)
fig.set_figheight(15)
i = 0

#increase figuresize
data_dir = Path("/home/smu/marceline/graph/fsr1767/closest80/ogle_files/")
for file in os.listdir("/home/smu/marceline/graph/fsr1767/closest80/ogle_files/sub/"):
    # --------- example
    df = pd.read_csv(f"ogle_files/{file}")
    print(df['ogle_id_vsys'].iloc[0])

    # grep RRLYR-21526 RRabc_ogleIV_gaia.cwv 
    time_of_brightness_maxima_81 = 2450000 + df['M0_2017'].iloc[0]
    pulsation_period_81 = df['per_2017'].iloc[0]
    ampV_81 = df['AmpI'].iloc[0]*1.6
    eampV_81 = 0.01 # np.array([0.01])
            
    class_star_81 = "RRab"
            
    time_of_observations_81 = (df['hjd'] + 2450000.0 + (1/24)).to_numpy()
    line_of_sight_velocity_81 = df['avg_rv'].to_numpy()
    uncertainty_line_of_sight_velocity_81 = df['total_erv'].to_numpy()

    vector_81 = np.array([ampV_81**3, ampV_81**2, ampV_81])
    derivative_vector_81 = np.array([ampV_81**2, ampV_81, 1.0])
            
    Amp_line_of_sight_vel_81 = scaling_relation_RRab @ vector_81
    uncertainty_Amp_line_of_sight_vel_81 = np.sqrt(vector_81 @ covariance_matrix_scaling_relation_RRab @ vector_81.T 
                                                        + ((scaling_relation_RRab[:3] @ derivative_vector_81)**2)*(eampV_81**2) + 6.3**2)                                          
    
    print(f"Predicted amplitude of the line of sight velocity and its error is: {Amp_line_of_sight_vel_81} ± {uncertainty_Amp_line_of_sight_vel_81} kms-1")

    if (class_star_81 == "RRab") and (pulsation_period_81 <= 0.55):
        p0 = np.array([-50.])

        
        res_81 = minimize(LOG_minus, x0=p0, args=(time_of_observations_81, 
                                              line_of_sight_velocity_81, 
                                              uncertainty_line_of_sight_velocity_81, 
                                              pulsation_period_81, 
                                              time_of_brightness_maxima_81, 
                                              Amp_line_of_sight_vel_81, 
                                              uncertainty_Amp_line_of_sight_vel_81, 
                                              template_fourier_rrab1, 
                                              f_spline_err_rrab1), method='BFGS') #SLSQP


        print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_81.x[0], np.sqrt(np.diag(res_81.hess_inv))[0]))
    elif (class_star_81 == "RRab") and (pulsation_period_81 > 0.55) and (pulsation_period_81 < 0.7):
        p0 = np.array([-50.])

        
        res_81 = minimize(LOG_minus, x0=p0, args=(time_of_observations_81, 
                                              line_of_sight_velocity_81, 
                                              uncertainty_line_of_sight_velocity_81, 
                                              pulsation_period_81, 
                                              time_of_brightness_maxima_81, 
                                              Amp_line_of_sight_vel_81, 
                                              uncertainty_Amp_line_of_sight_vel_81, 
                                              template_fourier_rrab2, 
                                              f_spline_err_rrab2), method='BFGS') #SLSQP


        print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_81.x[0], np.sqrt(np.diag(res_81.hess_inv))[0]))
    elif (class_star_81 == "RRab") and (pulsation_period_81 >= 0.7):
        p0 = np.array([-50.])

        
        res_81 = minimize(LOG_minus, x0=p0, args=(time_of_observations_81, 
                                              line_of_sight_velocity_81, 
                                              uncertainty_line_of_sight_velocity_81, 
                                              pulsation_period_81, 
                                              time_of_brightness_maxima_81, 
                                              Amp_line_of_sight_vel_81, 
                                              uncertainty_Amp_line_of_sight_vel_81, 
                                              template_fourier_rrab3, 
                                              f_spline_err_rrab3), method='BFGS') #SLSQP


        print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_81.x[0], np.sqrt(np.diag(res_81.hess_inv))[0]))
    else:
        print("is exactly 0.55 or 0.7")
    dafr.loc[(dafr['ogle_id_vsys']==df['ogle_id_vsys'].iloc[0]),'sys_vel'] = res_81.x[0]
    dafr.loc[(dafr['ogle_id_vsys']==df['ogle_id_vsys'].iloc[0]),'err_sys_vel'] = np.sqrt(np.diag(res_81.hess_inv))[0]
    #dafr.loc[(dafr['ogle_id_vsys']==df['ogle_id_vsys'].iloc[0]),'sys_vel'] = Amp_line_of_sight_vel_81


    phase_star_81 = np.mod(time_of_observations_81 - time_of_brightness_maxima_81, pulsation_period_81) / pulsation_period_81

    phase_star_model_81 = np.linspace(0, 1, 1000)

    model_velocity_rrab1_81 = function_fourier_fit(template_fourier_rrab2, phase_star_model_81)*Amp_line_of_sight_vel_81 + res_81.x[0]

    x=(i%3)
    y=(i//3)
    y_max = max(model_velocity_rrab1_81)
    y_min = min(model_velocity_rrab1_81)
    color = 'red' if (df['ogle_id_vsys'].iloc[0][-5:] == '22035') or (df['ogle_id_vsys'].iloc[0][-5:] == '22385') else 'gray'

    axs[x,y].set_xlim(0,1)
    axs[x,y].set_ylim(y_min-1,y_max+13)
    axs[x,y].plot(phase_star_model_81, model_velocity_rrab1_81, color, lw=6)
    axs[x,y].plot(phase_star_model_81, model_velocity_rrab1_81-10, color, lw=6, ls='--') #error amount
    axs[x,y].plot(phase_star_model_81, model_velocity_rrab1_81+10, color, lw=6, ls='--') #error amount
    axs[x,y].errorbar(phase_star_81, line_of_sight_velocity_81, yerr=uncertainty_line_of_sight_velocity_81, fmt="o", markersize=10, color='black', label=df['ogle_id_vsys'].iloc[0])
    axs[x,y].legend(loc="upper left", fontsize=15)
    i += 1


pdf_filename = f"/home/smu/marceline/graph/fsr1767/closest80/these6.jpg"
plt.savefig(pdf_filename)
dafr.to_csv("/home/smu/marceline/graph/fsr1767/closest80/closest_RR_FSR1767_with_avg.csv")
