from astropy.io import fits
from hvc_helpers import *
import platform

# plt.style.use('dark_background')
header = None
cube = None
# filey = './CAR_G07.fits'
filey = './GHIGLS_POLNOR_Tb.fits'
with fits.open(filey) as hdul:
    header = hdul[0].header
    cube = hdul[0].data
    if filey == './GHIGLS_POLNOR_Tb.fits':
        cube = cube[0]
    #cube = cube
    print(cube.shape)
interactive_cube = InteractiveCube(cube, header)
sliced_cube = interactive_cube.get_slice(min_v=-225000, max_v=-175000,
                                            min_y=41.1, max_y=41.9,
                                            min_x=125.75, max_x=124.75)

"""
fig = plt.figure()
ax = fig.add_subplot(1, 1, 1)
ax.set_aspect("equal")
plot_column_density(ax, sliced_cube)
plt.show()
plt.close()
"""
use_rhosa = True
if not use_rhosa:
    err = 0.03459759574465776*np.ones(len(sliced_cube.velocity))
    gauss = lambda x, a, mu, sigma: a*np.exp(-((x-mu)/(np.sqrt(2)*sigma))**2)
    gauss2 = lambda x, a1, mu1, sigma1, a2, mu2, sigma2: \
        gauss(x, a1, mu1, sigma1) + gauss(x, a2, mu2, sigma2)
    param_cube = curve_fit_cube(sliced_cube, gauss2, 
                                (1.229, -207.0, 2.37, 
                                0.317, -204.0, 7.83), 
                                errors_v=err)
    for i in range(param_cube.shape[1]):
        for j in range(param_cube.shape[2]):
            for k in range(param_cube.shape[0]):
                if param_cube[0, i, j] != np.nan:
                    param_cube[2, i, j] = np.abs(param_cube[2, i, j])
                    param_cube[5, i, j] = np.abs(param_cube[5, i, j])
                    if (param_cube[2, i, j] > 10.0 or param_cube[5, i, j] > 10.0
                        or param_cube[0, i, j] < err[0]
                        or param_cube[3, i, j] < err[0]):
                        for m in range(param_cube.shape[0]):
                            param_cube[m, i, j] = np.nan
else:
    from rohsa_interface import ROHSA
    import subprocess
    # rohsa = ROHSA(cube, header, './GHIGLS_POLNOR_Tb.fits')
    filename = "GHIGLS_POLNOR_Tb.dat" #@param
    fileout = "GHIGLS_POLNOR_Tb_run_0.dat" #@param
    filename_noise = ''
    n_gauss = 2          #@param {type:"slider", min:1, max:12, step:1}                                                                                                                                                                                                                             
    lambda_amp = 10 #@param {type:"slider", min:0, max:1000, step:1}
    lambda_mu = 10       #@param {type:"slider", min:0, max:1000, step:1}
    lambda_sig = 10      #@param {type:"slider", min:0, max:1000, step:1}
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
    core = ROHSA(sliced_cube.cube)            
    core.cube2dat(filename=filename)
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
    if platform.system != 'Windows':
        subprocess.run(["wsl", "nohup", "ROHSA", "parameters.txt"])
    else:
        subprocess.run(["ROHSA", "parameters.txt"])
    gaussian = core.read_gaussian(fileout)
    model = core.return_result_cube(gaussian=gaussian)
    param_cube = gaussian
    header = sliced_cube.header
    for i in range(param_cube.shape[1]):
        for j in range(param_cube.shape[2]):
            for k in range(6):
                if k in [1, 4]:
                    param_cube[k, i, j] = index_to_value(param_cube[k, i, j], 
                    header['CDELT3'], header['CRPIX3'], 
                            header['CRVAL3'])/1000
                elif k in [2, 5]:
                    param_cube[k, i, j] = index_to_value(param_cube[k, i, j], 
                    header['CDELT3'], 0.0, 0.0)/1000


plot_param_cube(sliced_cube, param_cube)

# Plot the principal axes.
pax1, pax2 = sliced_cube.get_principal_axis()
centre = sliced_cube.get_centre_of_mass()

fig = plt.figure()
ax = fig.add_subplot(1, 1, 1)
plot_column_density(ax, sliced_cube)
ax.arrow(centre[0], centre[1], pax1[1], pax1[0], color="black")
ax.arrow(centre[0], centre[1], pax2[1], pax2[0], color="black")
ax.arrow(centre[0], centre[1], -pax1[1], -pax1[0], color="black")
ax.arrow(centre[0], centre[1], -pax2[1], -pax2[0], color="black")
plt.show()
#plt.close()

from scipy.ndimage import rotate
square = sliced_cube.get_column_density()
square = rotate(square, -360*np.arctan(pax2[0]/pax2[1])/(2*np.pi))
fig = plt.figure()
axes = fig.subplots(nrows=2, ncols=2)
axes[0][0].set_title("Column Density Along Axis 1")
axes[0][1].set_title("Column Density Along Axis 2")
x1 = np.arange(0, square.shape[1], 1)
y1 = np.sum(square, axis=0)
y1 = y1*(np.max(x1))/(np.amax(y1) - np.amin(y1))
x2 = np.arange(0, square.shape[0], 1)
y2 = np.sum(square, axis=1)
y2 = y2*(np.max(x2))/(np.amax(y2) - np.amin(y2))
axes[0][0].set_aspect("equal")
axes[1][0].set_aspect("equal")
axes[1][1].set_aspect("equal")
axes[1][0].plot(x1, y1)
axes[1][1].plot(x2, y2)

ax = axes[0][0]
cs = ax.imshow(square)
ax.grid(linestyle="--", linewidth=0.3)

ax = axes[0][1]
cs = ax.imshow(square.T)
ax.grid(linestyle="--", linewidth=0.3)

plt.show()

rotated_param_cube = []
for i in range(len(param_cube)):
    square = list(rotate(param_cube[i], -360*np.arctan(pax2[0]/pax2[1])/(2*np.pi), cval=np.nan))
    rotated_param_cube.append(square)
rotated_param_cube = np.array(rotated_param_cube)
plot_param_cube(sliced_cube, rotated_param_cube)

v1 = np.amin(sliced_cube.velocity)
v2 = np.amax(sliced_cube.velocity)
square1 = np.zeros([rotated_param_cube.shape[1], rotated_param_cube.shape[2]])
square2 = np.zeros([rotated_param_cube.shape[1], rotated_param_cube.shape[2]])
for i in range(square1.shape[0]):
    for j in range(square1.shape[1]):
        if rotated_param_cube[2, i, j] != np.nan:
            square1[i, j] = get_integral(v1, v2, 
                                        rotated_param_cube[0, i, j], 
                                        rotated_param_cube[1, i, j], 
                                        np.abs(rotated_param_cube[2, i, j]))
            square2[i, j] = get_integral(v1, v2, 
                                        rotated_param_cube[3, i, j], 
                                        rotated_param_cube[4, i, j], 
                                        np.abs(rotated_param_cube[5, i, j]))
        if str(square1[i, j]) == 'nan':
            print(square1[i, j])
            square1[i, j] = 0.0
        if str(square2[i, j]) == 'nan':
            square2[i, j] = 0.0
plt.imshow(square1)


# The column density of each of the first gaussian on each
# the principal axis.
fig = plt.figure()
axes = fig.subplots(nrows=2, ncols=2)
axes[0][0].set_title("Column Density (First Gaussian)")
axes[0][1].set_title("Column Density (First Gaussian)")
x1 = np.arange(0, square1.shape[1], 1)
y1 = np.sum(square1, axis=0)
y1 = y1*(np.max(x1))/(np.amax(y1) - np.amin(y1))
x2 = np.arange(0, square1.shape[0], 1)
y2 = np.sum(square1, axis=1)
y2 = y2*(np.max(x2))/(np.amax(y2) - np.amin(y2))
axes[0][0].set_aspect("equal")
axes[1][0].set_aspect("equal")
axes[1][1].set_aspect("equal")
axes[1][0].plot(x1, y1)
axes[1][1].plot(x2, y2)
ax = axes[0][0]
cs = ax.imshow(square1)
ax.grid(linestyle="--", linewidth=0.3)

ax = axes[0][1]
cs = ax.imshow(square1.T)
ax.grid(linestyle="--", linewidth=0.3)
plt.show()


# The column density of each of the second gaussian on each
# the principal axis.
fig = plt.figure()
axes = fig.subplots(nrows=2, ncols=2)
axes[0][0].set_title("Column Density (Second Gaussian)")
axes[0][1].set_title("Column Density (Second Gaussian)")
x1 = np.arange(0, square2.shape[1], 1)
y1 = np.sum(square2, axis=0)
y1 = y1*(np.max(x1))/(np.amax(y1) - np.amin(y1))
x2 = np.arange(0, square2.shape[0], 1)
# x2 = np.linspace(0.0, 1.0, square1.shape[0])
y2 = np.sum(square2, axis=1)
y2 = y2*(np.max(x2))/(np.amax(y2) - np.amin(y2))
axes[0][0].set_aspect("equal")
axes[1][0].set_aspect("equal")
axes[1][1].set_aspect("equal")
axes[1][0].plot(x1, y1)
axes[1][1].plot(x2, y2)
ax = axes[0][0]
cs = ax.imshow(square2)
ax.grid(linestyle="--", linewidth=0.3)

ax = axes[0][1]
cs = ax.imshow(square2.T)
ax.grid(linestyle="--", linewidth=0.3)
plt.show()
plt.close()


# The fraction of cold to everything else
fig = plt.figure()
axes = fig.subplots(nrows=2, ncols=2)
axes[0][0].set_title("Fraction of Cold Stuff to Warm Stuff")
axes[0][1].set_title("Fraction of Cold Stuff to Warm Stuff")
fraction = np.zeros([square1.shape[0], square1.shape[1]])
# fraction = square1/(square1 + square2)
for i in range(fraction.shape[0]):
    for j in range(fraction.shape[1]):
        if (square1[i, j] + square2[i, j]) < 1e-50:
            fraction[i, j] = 0.0
        else:
            fraction[i, j] = square1[i, j]/(square1[i, j] + square2[i, j])
# x1 = np.arange(0, square1.shape[1], 1)
x1 = np.linspace(0.0, 1.0, square1.shape[1])
y1 = np.sum(fraction, axis=0)
y1 = y1*(np.max(x1))/(np.amax(y1) - np.amin(y1))
# x2 = np.arange(0, square1.shape[0], 1)
x2 = np.linspace(0.0, 1.0, square1.shape[0])
y2 = np.sum(fraction, axis=1)
y2 = y2*(np.max(x2))/(np.amax(y2) - np.amin(y2))
axes[0][0].set_aspect("equal")
axes[1][0].set_aspect("equal")
axes[1][1].set_aspect("equal")
axes[1][0].plot(x1, y1)
axes[1][1].plot(x2, y2)

ax = axes[0][0]
cs = ax.imshow(fraction)
ax.grid(linestyle="--", linewidth=0.3)

ax = axes[0][1]
cs = ax.imshow(fraction.T)
ax.grid(linestyle="--", linewidth=0.3)

plt.show()