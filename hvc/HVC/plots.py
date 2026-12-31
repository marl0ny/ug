from hvc_helpers import InteractiveCube, plot_column_density, get_chi_squared_reduced, chi_squared_red
import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
import os
from data import str_1sigfigs
from scipy.constants import k, m_e, m_p
from scipy.optimize import curve_fit

with fits.open('./GHIGLS_POLNOR_Tb.fits') as hdul:
    header = hdul[0].header
    # print(header)
    cube = hdul[0].data
    cube = cube[0]
    # print(cube.shape)

interactive_cube = InteractiveCube(cube, header)
int_cube = interactive_cube.get_slice(min_v=-225000, max_v=-175000, 
                              min_y=40.5, max_y=42.5, min_x=127.0, max_x=124.0)

spectrum = int_cube.get_mean_spectrum()
# static_cube = int_cube.get_slice(min_v=-225000, max_v=-180000, 
#                                  min_y=41.75, max_y=42.25, min_x=126.5, max_x=126.0)
# print(static_cube.get_array())
# stuff = static_cube.get_array() - np.average(static_cube.get_array()) 
# print(static)
static_cube = interactive_cube.get_slice(min_v=-225000, max_v=-175000, 
                              min_y=42.0, max_y=42.25, min_x=124.5, max_x=125.0)
static_cube_array = static_cube.get_array()
static = [np.sqrt(np.average(static_cube.get_array()[i]**2)) for i in range(static_cube.cube.shape[0])]
stuff = static - np.average(static)

static = static_cube_array
err = np.sqrt(np.sum(static**2))/static.size
# err = np.sqrt(np.average(static_cube_array**2))
# err = np.sqrt(np.dot(stuff, stuff)/static_cube_array.size)
err_scalar = err
print(err)

fig = plt.figure()
ax = fig.add_subplot(1, 1, 1)
ax.set_aspect("equal")
plot_column_density(ax, int_cube)
plt.show()
plt.close()

plt.title("Mean Spectrum")
plt.errorbar(int_cube.velocity, spectrum, yerr=err, fmt='none')
# vel = [int_cube.velocity[i] for i in range(len(int_cube.velocity) - 1, -1, -1)]
# spec = [spectrum[i] for i in range(len(spectrum) - 1, -1, -1)]
plt.scatter(int_cube.velocity, spectrum)
plt.grid()
plt.xlabel("Velocity (km/s)")
plt.show()
plt.close()


spectrum = int_cube.get_mean_spectrum()
velocity = int_cube.velocity

# Define gaussian functions
gauss = lambda x, a, sigma, mu: a*np.exp(-((x-mu)/(np.sqrt(2)*sigma))**2)
gauss_combined = lambda x, a1, sigma1, mu1, a2, sigma2, mu2: gauss(x, a1, sigma1, mu1) + gauss(x, a2, sigma2, mu2)

# Kinetic temperature function
m_h1 = m_e + m_p
get_temperature = lambda sigma: m_h1*(1000*sigma)**2/k


#gaussian = np.copy(cube_models[cube_name][0])
#model = np.copy(cube_models[cube_name][1])
#sliced_cube = cubes[cube_name]
#header = sliced_cube.header

# Setup plots
fig = plt.figure()
axes = fig.subplots(nrows=2, ncols=1)
# ax = fig.add_subplot(1, 1, 1)
axes[0].set_xlim(velocity[0], velocity[-1])
v = np.linspace(velocity[0], velocity[-1], 500)
axes[0].set_ylim(np.amin(spectrum) - 0.01, np.amax(spectrum) + 0.01)
color="black"
axes[0].scatter(velocity, np.array(spectrum)
, #label="data point", 
linewidth=0.1, color=color)
err = np.ones([len(velocity)])*err_scalar
axes[0].errorbar(velocity, spectrum, yerr=err, fmt='none' 
,#label="Uncertainty in the data point",
 color=color)
line0, = axes[0].plot(v, gauss(v, 0.150, 7.0, -210), label="gaussian 1: a₁exp(-(v-u₁)²/2σ₁²)", linestyle="--")
line1, = axes[0].plot(v, gauss(v, 0.02, 8.0, -200), label="gaussian 2: a₂exp(-(v-u₂)²/2σ₂²)", linestyle="--")
line2, = axes[0].plot(v, v, label="a₁exp(-(v-u₁)²/2σ₁²) + a₂exp(-(v-u₂)²/2σ₂²)", linewidth=2)
axes[0].grid()
axes[0].set_title("Spectrum (%s)" % "Plot")
axes[0].set_ylabel("Brightness")
text = axes[0].text(s="", x=(axes[0].get_xlim()[0] + axes[0].get_xlim()[1])/2.0 + 
                0.4*np.abs(axes[0].get_xlim()[0] - axes[0].get_xlim()[1]), 
                y=(axes[0].get_ylim()[0] + axes[0].get_ylim()[1])/2.0)
gauss_vals = [] 
roundy=str_1sigfigs
 
p, erry = curve_fit(gauss_combined, velocity, spectrum, sigma=err, 
                   p0=(0.01, 207, 0.5, 0.01, 207, 0.01))
a1, sigma1, mu1, a2, sigma2, mu2 = p
# a1, mu1, sigma1, a2, mu2, sigma2 = [np.mean(gaussian[i])
#                                 for i in range(gaussian.shape[0])]

y1 = gauss(v, a1, sigma1, mu1)
y2 = gauss(v, a2, sigma2, mu2)
line0.set_ydata(y1)
line1.set_ydata(y2)
line2.set_ydata(y1 + y2)
ydata = gauss(velocity, a1, sigma1, mu1) + gauss(velocity, a2, sigma2, mu2)

# chi2_red = chi_squared_red(np.array(spectrum), err, ydata)
# chi2_red = get_chi_squared_reduced(int_cube, gaussian)
chi = chi_squared_red(spectrum, err, ydata)
axes[0].text(axes[0].get_xlim()[0] + (axes[0].get_xlim()[1] - axes[0].get_xlim()[0])*0.8,
             axes[0].get_ylim()[0] + (axes[0].get_ylim()[1] - axes[0].get_ylim()[0])*0.8, r"$\chi_{red}^2$ " + "= %.2f" % chi)
# print(chi2_red)
# chi2_red = np.mean(chi2_red)
axes[1].set_ylim(-3.5*np.amax(np.abs(ydata - np.array(spectrum))),
            3.5*np.amax(np.abs(ydata - np.array(spectrum))))
axes[1].scatter(velocity, -ydata + np.array(spectrum))
axes[1].errorbar(velocity, -ydata + np.array(spectrum), yerr=err_scalar, fmt='none')
axes[1].set_xlabel("v (km/s)")
axes[1].set_ylabel("Residuals")
axes[1].set_xlim(velocity[0], velocity[-1])
axes[1].plot([velocity[0], velocity[-1]], [0.0, 0.0], color='black')
axes[1].grid()
axes[0].legend()
plt.show()
plt.close()