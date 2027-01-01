"""
This requires ipympl (pip install ipympl).
Without it the plots may not be visibe.
"""
import numpy as np
from astropy.io import fits
import os
from hvc_helpers import InteractiveCube
import subprocess
from rohsa_interface import ROHSA

# Obtain the data
# !rm -rf ./GHIGLS_POLNOR_Tb.fits
if not os.path.isfile('./GHIGLS_POLNOR_Tb.fits'): 
    subprocess.run(["wget", "https://www.cita.utoronto.ca/GHIGLS/FITS/GHIGLS_POLNOR_Tb.fits"])
try:
    with fits.open('./GHIGLS_POLNOR_Tb.fits') as hdul:
        header = hdul[0].header
        # print(header)
        cube = hdul[0].data
        cube = cube[0]
        # print(cube.shape)
except OSError:
    os.remove("./GHIGLS_POLNOR_Tb.fits")
    subprocess.run(["wget", "https://www.cita.utoronto.ca/GHIGLS/FITS/GHIGLS_POLNOR_Tb.fits"])
    with fits.open('./GHIGLS_POLNOR_Tb.fits') as hdul:
        header = hdul[0].header
        # print(header)
        cube = hdul[0].data
        cube = cube[0]
        # print(cube.shape)

# Define uncertainties
static = cube[650:654, int(cube.shape[1]*0.9), int(cube.shape[2]*0.7)]
# print(static)
stuff = static - np.average(static)
err = np.sqrt(np.dot(stuff, stuff)/len(static))
interactive_cube = InteractiveCube(cube, header)

# You may need to run this cell twice
# sliced_cube = interactive_cube.get_slice(min_v=-225000, max_v=-175000, 
#                                          min_y=40.5, max_y=42.5, min_x=127.0, max_x=124.0)
sliced_cube = interactive_cube.get_slice(min_v=-225000, max_v=-175000, 
                                         min_y=41.1, max_y=41.9, min_x=125.75, max_x=124.75)

header = sliced_cube.header

# Sum along the velocity axis to get a square that contains the column densities.
cube = sliced_cube.get_array()

# rohsa = ROHSA(cube, header, './GHIGLS_POLNOR_Tb.fits')

filename = "GHIGLS_POLNOR_Tb.fits" #@param
fileout = "GHIGLS_POLNOR_Tb_run_0.dat" #@param
filename_noise = ''
n_gauss = 3          #@param {type:"slider", min:1, max:12, step:1}                                                                                                                                                                                                                             
lambda_amp = 100 #@param {type:"slider", min:0, max:1000, step:1}
lambda_mu = 100       #@param {type:"slider", min:0, max:1000, step:1}
lambda_sig = 100      #@param {type:"slider", min:0, max:1000, step:1}
lambda_var_amp = 0.                                                                                                                                                                                                                                                           
lambda_var_mu = 0.                                                                                                                                                                                                                                                        
lambda_var_sig = 100.   #@param {type:"slider", min:0, max:10000, step:1}                                                                                                                                                                                                                                                            
amp_fact_init = 0.66  # times max amplitude of additional Gaussian                                                                                                                                                                                                                                                          
sig_init = 4.         # dispersion of additional Gaussian                                                                                                                                                                                                                                                                   
init_option = 'mean'  # init ROHSA with the mean or the std spectrum                                                                                                                                                                                                                                                      
maxiter_init = 15000  # max iteration for L-BFGS-B alogorithm init mean                                                                                                                                                                                                                                        
maxiter = 400         #@param {type:"slider", min:1, max:800, step:1}                                                                                                                                                                                                                                                         
m = 10                # number of corrections used in the limited memory matrix                                                                                                                                                                                                                               
noise = ".false."     # if false - STD map computed by ROHSA with lstd and ustd                                                                                                                                                                                                           
regul = ".true."      # if true - activate regulation                                                                                                                                                                                                                                                                 
descent = ".true."    #@param [".true.", ".false."]                                                                                                                                                                                                                       
lstd = 1              #@param {type:"slider", min:1, max:400, step:1}                                                                                                                                                                                                                
ustd = 20             #@param {type:"slider", min:1, max:400, step:1}                                                                                                                                                                                                                 
iprint = -1           #@param ["-1", "0", "1"]                                                                                                                                                                                                                                                                                      
iprint_init = -1      # print option init                                              
save_grid = ".false." #@param [".true.", ".false."] 

print(cube.shape)
print(cube)
core = ROHSA(cube, hdr=header)            
core.cube2dat(filename=fileout)
core.gen_parameters(filename=filename, 
                    fileout=fileout,  
                    n_gauss=n_gauss,
                    lambda_amp=lambda_amp,
                    lambda_mu=lambda_mu,
                    lambda_sig=lambda_sig,
                    lambda_var_sig=lambda_var_sig,
                    maxiter=maxiter,
                    descent=descent,
                    lstd=lstd,
                    ustd=ustd,
                    iprint=iprint,
                    save_grid=save_grid)