#!/usr/bin/env python
# coding: utf-8

# In[53]:


from astropy.io import ascii
from scipy.optimize import minimize
from scipy import interpolate

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib import gridspec

plt.rcParams['savefig.facecolor'] = 'white'
every = True if len(sys.argv)>=2 and sys.argv[1] == 'all' else False


# In[54]:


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



# In[59]:


# --------- example
jd_night1 = 2450000.0+(1/24)+7924.186302083312
jd_night2 = 2450000.0+(1/24)+7924.92260416667
jd_night3 = 2450000.0+(1/24)+7925.907395833172
jd_night4 = 2450000.0+(1/24)+7926.113836805569

# grep RRLYR-21526 RRabc_ogleIV_gaia.cwv 
time_of_brightness_maxima_81 = 2450000 + 7000.44926
pulsation_period_81 = 0.63644187
ampV_81 = 0.733*1.6
eampV_81 = 0.01 # np.array([0.01])
        
class_star_81 = "RRab"
        
time_of_observations_81 = np.array([jd_night1, jd_night2, jd_night3, jd_night4])
line_of_sight_velocity_81 = np.array([ -38.9975, -33.353750000000005, -78.68025, -40.50425])
uncertainty_line_of_sight_velocity_81 = np.array([5.362,7.42275,6.062000000000001, 8.01975])

vector_81 = np.array([ampV_81**3, ampV_81**2, ampV_81])
derivative_vector_81 = np.array([ampV_81**2, ampV_81, 1.0])
        
Amp_line_of_sight_vel_81 = scaling_relation_RRab @ vector_81
uncertainty_Amp_line_of_sight_vel_81 = np.sqrt(vector_81 @ covariance_matrix_scaling_relation_RRab @ vector_81.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_81)**2)*(eampV_81**2) + 6.3**2)                                          
    
print(f"Predicted amplitude of the line of sight velocity and its error is: {Amp_line_of_sight_vel_81} ± {uncertainty_Amp_line_of_sight_vel_81} kms-1")

###############
################
# --------- example
jd_night1 = 2450000.0+(1/24)+7924.186302083312
jd_night2 = 2450000.0+(1/24)+7924.92260416667
jd_night3 = 2450000.0+(1/24)+7926.113836805569

time_of_brightness_maxima_64 = 2450000 + 7000.56946
pulsation_period_64 = 0.57833907
ampV_64 = 0.434*1.6
eampV_64 = 0.01 # np.array([0.01])

        
class_star_64 = "RRab"
        
time_of_observations_64 = np.array([jd_night1,jd_night2,jd_night3])
line_of_sight_velocity_64 = np.array([-118.5675,-89.046,-77.41925])
uncertainty_line_of_sight_velocity_64 = np.array([5.202749999999999,9.41075,9.15775])

vector_64 = np.array([ampV_64**3, ampV_64**2, ampV_64])
derivative_vector_64 = np.array([ampV_64**2, ampV_64, 1.0])
        
Amp_line_of_sight_vel_64 = scaling_relation_RRab @ vector_64
uncertainty_Amp_line_of_sight_vel_64 = np.sqrt(vector_64 @ covariance_matrix_scaling_relation_RRab @ vector_64.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_64)**2)*(eampV_64**2) + 6.3**2)                                          
        
print(r"Predicted amplitude of the line of sight velocity and its error is: %.1f ± %.1f kms-1" %(Amp_line_of_sight_vel_64, 
                                                                                           uncertainty_Amp_line_of_sight_vel_64))

################
jd_night1 = 2450000.0+(1/24)+7924.186302083312
jd_night2 = 2450000.0+(1/24)+7925.907395833172
jd_night3 = 2450000.0+(1/24)+7926.113836805569

time_of_brightness_maxima_1 = 2450000 + 7000.27196
pulsation_period_1 = 0.69493766
ampV_1 = 0.634*1.6
eampV_1 = 0.01 # np.array([0.01])

        
class_star_1 = "RRab"
        
time_of_observations_1 = np.array([jd_night2,jd_night3])
line_of_sight_velocity_1 = np.array([-11.736,17.1475])
uncertainty_line_of_sight_velocity_1 = np.array([7.1485,9.39025])

vector_1 = np.array([ampV_1**3, ampV_1**2, ampV_1])
derivative_vector_1 = np.array([ampV_1**2, ampV_1, 1.0])
        
Amp_line_of_sight_vel_1 = scaling_relation_RRab @ vector_1
uncertainty_Amp_line_of_sight_vel_1 = np.sqrt(vector_1 @ covariance_matrix_scaling_relation_RRab @ vector_1.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_1)**2)*(eampV_1**2) + 6.3**2)                                          
        
print(r"Predicted amplitude of the line of sight velocity and its error is: %.1f ± %.1f kms-1" %(Amp_line_of_sight_vel_1, 
                                                                                           uncertainty_Amp_line_of_sight_vel_1))

################
jd_night2 = 2450000.0+(1/24)+7926.113836805569

time_of_brightness_maxima_2 = 2450000 + 7000.26239
pulsation_period_2 = 0.60845543
ampV_2 = 0.384*1.6
eampV_2 = 0.01 # np.array([0.01])

        
class_star_2 = "RRab"
        
time_of_observations_2 = np.array([jd_night2])
line_of_sight_velocity_2 = np.array([41.0115])
uncertainty_line_of_sight_velocity_2 = np.array([6.585500000000001])

vector_2 = np.array([ampV_2**3, ampV_2**2, ampV_2])
derivative_vector_2 = np.array([ampV_2**2, ampV_2, 1.0])
        
Amp_line_of_sight_vel_2 = scaling_relation_RRab @ vector_2
uncertainty_Amp_line_of_sight_vel_2 = np.sqrt(vector_2 @ covariance_matrix_scaling_relation_RRab @ vector_2.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_2)**2)*(eampV_2**2) + 6.3**2)                                          
        
print(r"Predicted amplitude of the line of sight velocity and its error is: %.1f ± %.1f kms-1" %(Amp_line_of_sight_vel_2, 
                                                                                           uncertainty_Amp_line_of_sight_vel_2))

################
jd_night1 = 2450000.0+(1/24)+7924.186302083312
jd_night2 = 2450000.0+(1/24)+7924.92260416667
jd_night3 = 2450000.0+(1/24)+7925.907395833172

time_of_brightness_maxima_3 = 2450000 + 7000.42946
pulsation_period_3 = 0.60415782
ampV_3 = 0.471*1.6
eampV_3 = 0.01 # np.array([0.01])

        
class_star_3 = "RRab"
        
time_of_observations_3 = np.array([jd_night1,jd_night2,jd_night3])
line_of_sight_velocity_3 = np.array([-55.5785,-43.609249999999996,-40.68775])
uncertainty_line_of_sight_velocity_3 = np.array([4.5265,5.07175,8.859])

vector_3 = np.array([ampV_3**3, ampV_3**2, ampV_3])
derivative_vector_3 = np.array([ampV_3**2, ampV_3, 1.0])
        
Amp_line_of_sight_vel_3 = scaling_relation_RRab @ vector_3
uncertainty_Amp_line_of_sight_vel_3 = np.sqrt(vector_3 @ covariance_matrix_scaling_relation_RRab @ vector_3.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_3)**2)*(eampV_3**2) + 6.3**2)                                          
        
print(r"Predicted amplitude of the line of sight velocity and its error is: %.1f ± %.1f kms-1" %(Amp_line_of_sight_vel_3, 
                                                                                           uncertainty_Amp_line_of_sight_vel_3))

################
jd_night2 = 2450000.0+(1/24)+7925.907395833172

time_of_brightness_maxima_4 = 2450000 + 7000.05127
pulsation_period_4 = 0.51771056
ampV_4 = 0.416*1.6
eampV_4 = 0.01 # np.array([0.01])

        
class_star_4 = "RRab"
        
time_of_observations_4 = np.array([jd_night2])
line_of_sight_velocity_4 = np.array([-121.40666666666668])
uncertainty_line_of_sight_velocity_4 = np.array([15.317333333333332])

vector_4 = np.array([ampV_4**3, ampV_4**2, ampV_4])
derivative_vector_4 = np.array([ampV_4**2, ampV_4, 1.0])
        
Amp_line_of_sight_vel_4 = scaling_relation_RRab @ vector_4
uncertainty_Amp_line_of_sight_vel_4 = np.sqrt(vector_4 @ covariance_matrix_scaling_relation_RRab @ vector_4.T 
                                                    + ((scaling_relation_RRab[:3] @ derivative_vector_4)**2)*(eampV_4**2) + 6.3**2)                                          
        
print(r"Predicted amplitude of the line of sight velocity and its error is: %.1f ± %.1f kms-1" %(Amp_line_of_sight_vel_4, 
                                                                                           uncertainty_Amp_line_of_sight_vel_4))

# In[60]:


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


# ## Using Scipy library

# In[69]:


if (class_star_81 == "RRab") and (pulsation_period_81 < 0.55):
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

if (class_star_81 == "RRab") and (pulsation_period_81 > 0.55):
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

if (class_star_64 == "RRab") and (pulsation_period_64 > 0.55) and (pulsation_period_64 < 0.7):
    
    p0 = np.array([-50.])

    res_64 = minimize(LOG_minus, x0=p0, args=(time_of_observations_64, 
                                          line_of_sight_velocity_64, 
                                          uncertainty_line_of_sight_velocity_64, 
                                          pulsation_period_64, 
                                          time_of_brightness_maxima_64, 
                                          Amp_line_of_sight_vel_64, 
                                          uncertainty_Amp_line_of_sight_vel_64, 
                                          template_fourier_rrab2, 
                                          f_spline_err_rrab2), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_64.x[0], np.sqrt(np.diag(res_64.hess_inv))[0]))

if (class_star_1 == "RRab") and (pulsation_period_1 < 0.55):
    p0 = np.array([-50.])

    
    res_1 = minimize(LOG_minus, x0=p0, args=(time_of_observations_1, 
                                          line_of_sight_velocity_1, 
                                          uncertainty_line_of_sight_velocity_1, 
                                          pulsation_period_1, 
                                          time_of_brightness_maxima_1, 
                                          Amp_line_of_sight_vel_1, 
                                          uncertainty_Amp_line_of_sight_vel_1, 
                                          template_fourier_rrab1, 
                                          f_spline_err_rrab1), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_1.x[0], np.sqrt(np.diag(res_1.hess_inv))[0]))

if (class_star_1 == "RRab") and (pulsation_period_1 > 0.55):
    p0 = np.array([-50.])

    
    res_1 = minimize(LOG_minus, x0=p0, args=(time_of_observations_1, 
                                          line_of_sight_velocity_1, 
                                          uncertainty_line_of_sight_velocity_1, 
                                          pulsation_period_1, 
                                          time_of_brightness_maxima_1, 
                                          Amp_line_of_sight_vel_1, 
                                          uncertainty_Amp_line_of_sight_vel_1, 
                                          template_fourier_rrab2, 
                                          f_spline_err_rrab2), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_1.x[0], np.sqrt(np.diag(res_1.hess_inv))[0]))

if (class_star_2 == "RRab") and (pulsation_period_2 < 0.55):
    p0 = np.array([-50.])

    
    res_2 = minimize(LOG_minus, x0=p0, args=(time_of_observations_2, 
                                          line_of_sight_velocity_2, 
                                          uncertainty_line_of_sight_velocity_2, 
                                          pulsation_period_2, 
                                          time_of_brightness_maxima_2, 
                                          Amp_line_of_sight_vel_2, 
                                          uncertainty_Amp_line_of_sight_vel_2, 
                                          template_fourier_rrab1, 
                                          f_spline_err_rrab1), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_2.x[0], np.sqrt(np.diag(res_2.hess_inv))[0]))

if (class_star_2 == "RRab") and (pulsation_period_2 > 0.55):
    p0 = np.array([-50.])

    
    res_2 = minimize(LOG_minus, x0=p0, args=(time_of_observations_2, 
                                          line_of_sight_velocity_2, 
                                          uncertainty_line_of_sight_velocity_2, 
                                          pulsation_period_2, 
                                          time_of_brightness_maxima_2, 
                                          Amp_line_of_sight_vel_2, 
                                          uncertainty_Amp_line_of_sight_vel_2, 
                                          template_fourier_rrab2, 
                                          f_spline_err_rrab2), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_2.x[0], np.sqrt(np.diag(res_2.hess_inv))[0]))

if (class_star_3 == "RRab") and (pulsation_period_3 > 0.55):
    p0 = np.array([-50.])

    
    res_3 = minimize(LOG_minus, x0=p0, args=(time_of_observations_3, 
                                          line_of_sight_velocity_3, 
                                          uncertainty_line_of_sight_velocity_3, 
                                          pulsation_period_3, 
                                          time_of_brightness_maxima_3, 
                                          Amp_line_of_sight_vel_3, 
                                          uncertainty_Amp_line_of_sight_vel_3, 
                                          template_fourier_rrab2, 
                                          f_spline_err_rrab2), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_3.x[0], np.sqrt(np.diag(res_3.hess_inv))[0]))

if (class_star_4 == "RRab") and (pulsation_period_4 < 0.55):
    p0 = np.array([-50.])

    
    res_4 = minimize(LOG_minus, x0=p0, args=(time_of_observations_4, 
                                          line_of_sight_velocity_4, 
                                          uncertainty_line_of_sight_velocity_4, 
                                          pulsation_period_4, 
                                          time_of_brightness_maxima_4, 
                                          Amp_line_of_sight_vel_4, 
                                          uncertainty_Amp_line_of_sight_vel_4, 
                                          template_fourier_rrab1, 
                                          f_spline_err_rrab1), method='BFGS') #SLSQP


    print("Determined systemic velocity and its uncertainty is: %.14f ± %.14f kms-1" %(res_4.x[0], np.sqrt(np.diag(res_4.hess_inv))[0]))


# In[67]:

#print(info['source_id'])
pdf_filename = "4RRAB.pdf"
pdf_pages = PdfPages(pdf_filename)

phase_star_81 = np.mod(time_of_observations_81 - time_of_brightness_maxima_81, pulsation_period_81) / pulsation_period_81

phase_star_model_81 = np.linspace(0, 1, 1000)

model_velocity_rrab1_81 = function_fourier_fit(template_fourier_rrab2, phase_star_model_81)*Amp_line_of_sight_vel_81 + res_81.x[0]

fig, axs=plt.subplots(3,2)
#plt.subplots_adjust(hspace=0.4)

axs[0,0].set_xlim(0,1)
axs[0,0].set_ylim(-100,-15)
axs[0,0].plot(phase_star_model_81, model_velocity_rrab1_81, 'green', lw=6)
axs[0,0].errorbar(phase_star_81, line_of_sight_velocity_81, yerr=uncertainty_line_of_sight_velocity_81, fmt="o", markersize=10, color='black', label="OGLE-22035")
axs[0,0].set_ylabel("RV (km/s)", fontsize=14)
#axs[0].set_title("OGLE-35381")
axs[0,0].legend(loc="upper left")

########
########

# time_of_brightness_maxima_64 = 2450000 + 7000.18105
# pulsation_period_64 = 0.59270079
# time_of_observations_64 = jd_night1

phase_star_64 = np.mod(time_of_observations_64 - time_of_brightness_maxima_64, pulsation_period_64) / pulsation_period_64

phase_star_model_64 = np.linspace(0, 1, 1000)

model_velocity_rrab1_64 = function_fourier_fit(template_fourier_rrab2, phase_star_model_64)*Amp_line_of_sight_vel_64 + res_64.x[0]

axs[0,1].set_xlim(0,1)
axs[0,1].set_ylim(-130,-45)
axs[0,1].plot(phase_star_model_64, model_velocity_rrab1_64, 'green', lw=6)
axs[0,1].errorbar(phase_star_64, line_of_sight_velocity_64, yerr=uncertainty_line_of_sight_velocity_64, fmt="o", markersize=10, color='black', label="OGLE-21526")
axs[0,1].set_xlabel("Phase", fontsize=14)
#axs[1,1].set_ylabel("RV (km/s)", fontsize=14)
axs[0,1].legend(loc="upper left")
#axs[3].set_title("OGLE-35364")

#plt.subplots_adjust(hspace=1.0)

########
########

phase_star_1 = np.mod(time_of_observations_1 - time_of_brightness_maxima_1, pulsation_period_1) / pulsation_period_1

phase_star_model_1 = np.linspace(0, 1, 1000)

model_velocity_rrab1_1 = function_fourier_fit(template_fourier_rrab2, phase_star_model_1)*Amp_line_of_sight_vel_1 + res_1.x[0]

axs[1,0].set_xlim(0,1)
axs[1,0].set_ylim(-20,65)
axs[1,0].plot(phase_star_model_1, model_velocity_rrab1_1, 'green', lw=6)
axs[1,0].errorbar(phase_star_1, line_of_sight_velocity_1, yerr=uncertainty_line_of_sight_velocity_1, fmt="o", markersize=10, color='black', label="OGLE-22176")
axs[1,0].set_xlabel("Phase", fontsize=14)
#axs[1,1].set_ylabel("RV (km/s)", fontsize=14)
axs[1,0].legend(loc="upper left")
#axs[3].set_title("OGLE-35364")

#plt.subplots_adjust(hspace=1.0)

########
########

phase_star_2 = np.mod(time_of_observations_2 - time_of_brightness_maxima_2, pulsation_period_2) / pulsation_period_2

phase_star_model_2 = np.linspace(0, 1, 1000)

model_velocity_rrab1_2 = function_fourier_fit(template_fourier_rrab2, phase_star_model_2)*Amp_line_of_sight_vel_2 + res_2.x[0]

axs[1,1].set_xlim(0,1)
axs[1,1].set_ylim(-20,65)
axs[1,1].plot(phase_star_model_2, model_velocity_rrab1_2, 'green', lw=6)
axs[1,1].errorbar(phase_star_2, line_of_sight_velocity_2, yerr=uncertainty_line_of_sight_velocity_2, fmt="o", markersize=10, color='black', label="OGLE-22342")
axs[1,1].set_xlabel("Phase", fontsize=14)
#axs[1,1].set_ylabel("RV (km/s)", fontsize=14)
axs[1,1].legend(loc="upper left")

########
########

phase_star_3 = np.mod(time_of_observations_3 - time_of_brightness_maxima_3, pulsation_period_3) / pulsation_period_3

phase_star_model_3 = np.linspace(0, 1, 1000)

model_velocity_rrab1_3 = function_fourier_fit(template_fourier_rrab2, phase_star_model_3)*Amp_line_of_sight_vel_3 + res_3.x[0]

axs[2,0].set_xlim(0,1)
axs[2,0].set_ylim(-70,15)
axs[2,0].plot(phase_star_model_3, model_velocity_rrab1_3, 'green', lw=6)
axs[2,0].errorbar(phase_star_3, line_of_sight_velocity_3, yerr=uncertainty_line_of_sight_velocity_3, fmt="o", markersize=10, color='black', label="OGLE-22385")
axs[2,0].set_xlabel("Phase", fontsize=14)
#axs[1,1].set_ylabel("RV (km/s)", fontsize=14)
axs[2,0].legend(loc="upper left")

########
########

# phase_star_4 = np.mod(time_of_observations_4 - time_of_brightness_maxima_4, pulsation_period_4) / pulsation_period_4
#
# phase_star_model_4 = np.linspace(0, 1, 1000)
#
# model_velocity_rrab1_4 = function_fourier_fit(template_fourier_rrab1, phase_star_model_4)*Amp_line_of_sight_vel_4 + res_4.x[0]
#
# axs[2,1].set_xlim(0,1)
# #axs[2,1].set_ylim(1890,1975)
# axs[2,1].plot(phase_star_model_4, model_velocity_rrab1_4, 'green', lw=6)
# axs[2,1].errorbar(phase_star_4, line_of_sight_velocity_4, yerr=uncertainty_line_of_sight_velocity_4, fmt="o", markersize=10, color='black', label="OGLE-22795")
# axs[2,1].set_xlabel("Phase", fontsize=14)
# #axs[1,1].set_ylabel("RV (km/s)", fontsize=14)
# axs[2,1].legend(loc="upper left")

pdf_pages.savefig(fig)

pdf_pages.close()
plt.close(fig)
