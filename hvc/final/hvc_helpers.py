import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scipy.constants as constants


def index_to_value(index, cdelt, crpix, crval):
    """
    Using the CDELT, CRPIX , and CRVAL values defined in the fits file header,
    transform a pixel location into a value, such as turning index 10 into -100 m/s.
    """
    return cdelt*(index - crpix) + crval


def value_to_index(value, cdelt, crpix, crval):
    """
    Using the CDELT, CRPIX , and CRVAL values defined in the fits file header,
    transform a value into a pixel, such as turning -100 m/s into index 10.
    """
    return int((value - crval)/cdelt + crpix)


def scale_rohsa_parameters(gaussian, header):
    """
    Scale the parameters produced by ROHSA so that they are in cgs units.
    """
    for i in range(gaussian.shape[0]):
        for j in range(gaussian.shape[1]):
            for k in range(gaussian.shape[2]):
                if (i % 3 == 1):
                    gaussian[i, j, k] = index_to_value(gaussian[i, j, k], 
                                                    header['CDELT3'], 
                                                    header['CRPIX3'], 
                                                    header['CRVAL3'])/1000.0
                elif (i % 3 == 2):
                    gaussian[i, j, k] = np.abs(index_to_value(gaussian[i, j, k], 
                                                header['CDELT3'], 0.0, 0.0)/1000.0)


class InteractiveCube:
    """
    InteractiveCube class.

    """
    def __init__(self, original_cube, header, unc=None, no_plot=False):
        """
        Initializer.

        :param original_cube: the raw NumPy array.
        :param header: the header from the fits file.
        """
        self.cube = original_cube
        self.unc = unc
        self._y_len = np.size(self.cube, 1)
        self.header = header
        if not no_plot:
            self.figure = plt.figure()
            ax = self.figure.add_subplot(1, 1, 1)
            ax.set_aspect('equal')
        else:
            self.figure = None

    def get_array(self) -> np.ndarray:
        """
        Get the numpy array of the data.

        :return: the cube array.
        """
        return self.cube

    def get_uncertainties(self) -> np.ndarray:
        """
        """
        return self.unc
        
    def get_slice(self, min_v, max_v, min_y, max_y, min_x, max_x):
        """
        Get a slice the cube using velocity, y, and x to specify the slice.

        :param min_v: minimum velocity
        :param max_v: maximum velocity
        :param min_y: minimum y
        :param max_y: maximum y
        :param min_x: minimum x
        :param max_x: maximum x
        :return: InteractiveCube
        """
        header = self.header
        index0_min = value_to_index(min_v, 
                                    header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        index0_max = value_to_index(max_v, 
                                    header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        index1_min = value_to_index(min_y, 
                                    header['CDELT2'], header['CRPIX2'], header['CRVAL2'])
        index1_max = value_to_index(max_y, 
                                    header['CDELT2'], header['CRPIX2'], header['CRVAL2'])
        index2_min = value_to_index(min_x, 
                                    header['CDELT1'], header['CRPIX1'], header['CRVAL1'])
        index2_max = value_to_index(max_x, 
                                    header['CDELT1'], header['CRPIX1'], header['CRVAL1'])
        return self.get_index_sice(index0_min, index0_max, 
                                   index1_min, index1_max, 
                                   index2_min, index2_max)
        
    def get_index_sice(self, index0_min, index0_max, 
                       index1_min, index1_max, 
                       index2_min, index2_max):
        """
        Get a slice of the cube using array indices.

        :param index0_min:
        :param index0_max:
        :param index1_min:
        :param index1_max:
        :param index2_min:
        :param index2_max:
        :return:
        """
        header = self.header
        cube = self.cube
        if index0_min > index0_max:
            index0_min, index0_max = index0_max, index0_min
        if index1_min > index1_max:
            index1_min, index1_max = index1_max, index1_min
        if index2_min > index2_max:
            index2_min, index2_max = index2_max, index2_min
        new_cube = cube[index0_min: index0_max, 
                        index1_min: index1_max,
                        index2_min: index2_max]
        if self.unc is not None:
            if len(self.unc.shape) == 2:
                new_unc = self.unc[index1_min: index1_max,
                            index2_min: index2_max]
            elif len(self.unc.shape) == 3:
                new_unc = self.unc[index1_min: index1_max,
                            index2_min: index2_max]
        else:
            new_unc = None
        new_header = header.copy()
        new_header['CRPIX1'] = -index2_min + header['CRPIX1']
        new_header['CRPIX2'] = -index1_min + header['CRPIX2'] 
        new_header['CRPIX3'] = -index0_min + header['CRPIX3'] 
        new_interactive_cube = InteractiveCube(new_cube, new_header, 
                                               unc=new_unc,
                                               no_plot=True)
        # print(new_interactive_cube.get_array().shape)
        # print(self == new_interactive_cube)
        return new_interactive_cube
    
    def setup_plot(self, initial_index=0):
        plt.ioff()
        header = self.header
        # TODO: there may be an error here.
        max_x = np.size(self.cube, 2) - 1
        max_y = np.size(self.cube, 1) - 1
        left = index_to_value(0, header['CDELT1'], 
                              header['CRPIX1'], header['CRVAL1'])
        right = index_to_value(max_x, header['CDELT1'], 
                               header['CRPIX1'], header['CRVAL1'])
        bottom = index_to_value(max_y, header['CDELT2'], 
                                header['CRPIX2'], header['CRVAL2'])
        top =index_to_value(0, header['CDELT2'], 
                            header['CRPIX2'], header['CRVAL2'])
        ax = self.figure.get_axes()[0]
        self.image = ax.imshow(self.cube[initial_index]
                               ,extent=(left, right, bottom, top)
                               ,cmap='gray'
                              )
        ax.set_ylabel("galactic latitude (%s)" % (header['CUNIT2']))
        ax.set_xlabel("galactic longitude (%s)" % (header['CUNIT1']))
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        x_plot_centre = (xlim[0] + xlim[1])/2
        y_plot_centre = (ylim[0] + ylim[1])/2
        x_plot_size = np.abs(xlim[1] - xlim[0])
        y_plot_size = np.abs(ylim[1] - ylim[0])
        x_text_position = x_plot_centre + 0.4*x_plot_size
        y_text_position = y_plot_centre - 0.4*y_plot_size
        self.text = ax.text(s="v", 
                            x=x_text_position, 
                            y=y_text_position, 
                            color="white")
        plt.ion()
    
    def interact_velocity(self, velocity) -> None:
        """
        Plot a velocity slice of the cube.
        This method is used by the ipython widgets interact.

        :param velocity:
        :return: None
        """
        cube = self.cube
        header = self.header
        index = value_to_index(velocity, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        if 0 <= index < np.size(self.cube, 0):
            self.image.set_data(cube[index])
        velocity = index_to_value(index, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        self.text.set_text("v=%.0f %s" % (velocity, header['CUNIT3']))
        plt.draw()
        
    def interact_velocity_index(self, index):
        """
        Plot an index slice of the cube where these indices are in the velocities.
        This method is used by the ipython widgets interact.
        """
        header = self.header
        if 0 <= index < np.size(self.cube, 0):
            self.image.set_data(self.cube[index])
        velocity = index_to_value(index, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        self.text.set_text("v=%.0f %s" % (velocity, self.header['CUNIT3']))
        # plt.draw()

    def get_column_density(self):
        """
        Get the column density.
        """
        return np.sum(self.cube*np.abs(self.header['CDELT3']), axis=0)

    @property
    def x(self) -> np.ndarray:
        """
        Get the properly scaled x values, i.e. the one with 1 in the header.
        """
        x = np.arange(0, np.size(self.cube, 2), 1)
        header = self.header
        return index_to_value(x, header['CDELT1'], header['CRPIX1'], header['CRVAL1'])

    @property
    def y(self) -> np.ndarray:
        """
        Get the properly scaled y values, i.e. the one with 2 in the header.
        """
        y = np.arange(0, self._y_len, 1)
        header = self.header
        return index_to_value(y, header['CDELT2'], header['CRPIX2'], header['CRVAL2'])

    @property
    def velocity(self) -> np.ndarray:
        header = self.header
        return index_to_value(np.arange(0, self.cube.shape[0], 1), 
                              header['CDELT3'], header['CRPIX3'], 
                              header['CRVAL3'])/1000

    def get_mean_spectrum(self) -> np.ndarray:
        """
        Get the mean spectrum.

        :return: the mean spectrum.
        """
        return np.array([np.mean(self.cube[i]) for i in range(self.cube.shape[0])])

    def get_extent(self) -> tuple:
        """
        Get the maximum and minimum values of the 
        longitude and latitude of the cube.

        :return: The extent
        """
        y = np.copy(self.y)
        return (np.amax(self.x), np.amin(self.x),
                np.amax(y), np.amin(y))

    def get_inertia_tensor(self) -> np.ndarray:
        """
        Get the inertia tensor of this cube.
        """
        inertia = np.zeros([2, 2])
        square = self.get_column_density()
        for i in range(len(self.x)):
            for j in range(len(self.y)):
                x = self.x[i]
                y = self.y[j]
                inertia[0][0] += square[j, i]*y**2
                inertia[1][1] += square[j, i]*x**2
                inertia[0][1] += -square[j, i]*x*y
                inertia[1][0] += -square[j, i]*x*y
        return inertia

    def get_centre_of_mass(self) -> np.ndarray:
        """
        Get the centre of mass of this cube.
        """
        mean = np.zeros([2])
        square = self.get_column_density()
        for i in range(len(self.x)):
            for j in range(len(self.y)):
                x = self.x[i]
                y = self.y[j]
                mean[0] += square[j, i]*x
                mean[1] += square[j, i]*y
        mean = mean/np.sum(square)
        return mean

    def get_principal_axis(self) -> np.ndarray:
        """
        Get the principal axis
        """
        inertia = self.get_inertia_tensor()
        _, eig_vectors = np.linalg.eig(inertia)
        return eig_vectors.T


def plot_column_density(ax, cube: InteractiveCube) -> None:
    """
    Plot the column density.

    :param ax: Matplotlib plotting object
    :param cube: InteractiveCube
    :return: None
    """
    ax.set_aspect("equal")
    ax.set_title("Column density")
    square = cube.get_column_density()
    cs = ax.imshow(square, extent=cube.get_extent())
    ax.set_xlabel("galactic longitude (deg)")
    ax.set_ylabel("galactic latitude (deg)")
    ax.grid(linestyle="--", linewidth=0.3)


def curve_fit_cube(interactive_cube: InteractiveCube, 
                   function, initial_parameters, errors_v=None):
    """
    Get a curve fit of the cube.
    """
    cube = interactive_cube.get_array()
    velocity = interactive_cube.velocity
    # print(velocity)
    param_cube = np.zeros([len(initial_parameters), cube.shape[1], cube.shape[2]])
    for i in range(cube.shape[1]):
        for j in range(cube.shape[2]):
            try:
                params, _ = curve_fit(function, velocity, cube[:, i, j], 
                                      p0=initial_parameters,
                                      sigma=errors_v)
                for k in range(len(params)):
                    # print(params[k])
                    param_cube[k, i, j] = params[k]
                    # print(param_cube[k, i, j])
            except RuntimeError:
                for k in range(len(params)):
                    param_cube[k, i, j] = np.nan
    return param_cube


def plot_param_cube(sliced_cube, param_cube):
    fig = plt.figure()
    fig.suptitle("HVC Parameter Maps")
    axes = fig.subplots(nrows=2, ncols=3)
    extent = sliced_cube.get_extent()
    for i in range(param_cube.shape[1]):
        for j in range(param_cube.shape[2]):
            param_cube[2][i][j] = np.abs(param_cube[2][i][j])
            param_cube[5][i][j] = np.abs(param_cube[5][i][j])
    vmin = []
    vmin.append(np.amin(param_cube[0]) if 
                np.amin(param_cube[0]) < np.amin(param_cube[3]) else 
                np.amin(param_cube[3]))
    vmin.append(np.amin(param_cube[1]) if 
                np.amin(param_cube[1]) < np.amin(param_cube[4]) else 
                np.amin(param_cube[4]))
    vmin.append(np.amin(param_cube[2]) if 
                np.amin(param_cube[2]) < np.amin(param_cube[5]) else 
                np.amin(param_cube[5]))
    vmax = []
    vmax.append(np.amax(param_cube[0]) if 
                np.amax(param_cube[0]) > np.amax(param_cube[3]) else 
                np.amax(param_cube[3]))
    vmax.append(np.amax(param_cube[1]) if 
                np.amax(param_cube[1]) > np.amax(param_cube[4]) else 
                np.amax(param_cube[4]))
    vmax.append(np.amax(param_cube[2]) if 
                np.amax(param_cube[2]) > np.amax(param_cube[5]) else 
                np.amax(param_cube[5]))
    for i in range(0, 3):
        if i == 0:
            axes[0][i].set_title("Amplitude $a$")
        if i == 1:
            axes[0][i].set_title("Average Velocity $\mu$")
        if i == 2:
            axes[0][i].set_title("Velocity Dispersion $\sigma$")
        axes[1][i].set_xlabel("galactic longitude (deg)")
        if i == 0:
            axes[0][i].set_ylabel("galactic latitude (deg)")
            axes[1][i].set_ylabel("galactic latitude (deg)")
        axes[0][i].set_aspect("equal")
        cs = axes[0][i].imshow(param_cube[i], extent=extent)
        if i == 1:
            cb = fig.colorbar(cs, ax=axes[0][i])
            cb.ax.set_ylabel("mean velocity (km/s)")
        elif i == 0:
            cb = fig.colorbar(cs, ax=axes[0][i])
            cb.ax.set_ylabel("Brightness")
        elif i == 2:
            cb = fig.colorbar(cs, ax=axes[0][i])
            cb.ax.set_ylabel("velocity dispersion (km/s)")
        axes[1][i].set_aspect("equal")
        cs = axes[1][i].imshow(param_cube[i + 3])
        if i == 1:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("mean velocity (km/s)")
        elif i == 0:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("Brightness")
        elif i == 2:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("velocity dispersion (km/s)")
    plt.show()
    plt.savefig(fname="plot.png")
    # plt.close()


def plot_temperatures(sliced_cube, param_cube):
    m_h1 = constants.m_p + constants.m_e
    get_temperature = lambda sigma: m_h1*(1000*sigma)**2/constants.k
    fig = plt.figure()
    axes = fig.subplots(nrows=2, ncols=3)
    extent = sliced_cube.get_extent()
    axes[0][0].set_title("Column Density of Each Gaussian")
    axes[0][1].set_title("Velocity Dispersion $/sigma$")
    axes[0][2].set_title("Temperature (K)")
    axes[0][0].set_ylabel("galactic latitude (deg)")
    axes[1][0].set_ylabel("galactic latitude (deg)")
    cs = axes[0][0].imshow(param_cube[0], extent=extent)
    cs = axes[1][0].imshow(param_cube[3], extent=extent)
    cs = axes[0][1].imshow(param_cube[2], extent=extent)
    cs = axes[1][1].imshow(param_cube[5], extent=extent)
    cs = axes[0][2].imshow(get_temperature(param_cube[2]), extent=extent)
    cs = axes[1][2].imshow(get_temperature(param_cube[5]), extent=extent)
    # cb = fig.colorbar(cs, ax=axes[0][1])
    # cb.ax.set_ylabel("Velocity Dispersion (km/s)")
    # cs = axes[0][i].imshow(param_cube[i], extent=extent)
    # cb = fig.colorbar(cs, ax=axes[1][1])
    # cb.ax.set_ylabel("Velocity Dispersion (km/s)")
    for i in range(2):
        for j in range(3):
            axes[i][j].set_aspect("equal")
    plt.show()
    plt.savefig(fname="plot.png")
    # plt.close()


def get_integral(v1, v2, a, mu, sigma):
    return np.sqrt(2*np.pi*sigma**2)*a


def get_integral2(v1, v2, a1, mu1, sigma1, a2, mu2, sigma2):
    return get_integral(v1, v2, a1, sigma1, mu1) + get_integral(v1, v2, a2, sigma2, mu2)

def get_integral_n(p):
    total = np.sum([np.sqrt(2.0*np.pi*p[i*3+2]**2)*p[i*3] 
                    for i in range(len(p)//3)])


def chi_squared(y_d, y_u, y):
    chi = np.sum(((y_d - y)/y_u)**2)
    return chi


def chi_squared_red(y_d, y_u, y):
    n = len(y_d)
    chi = np.sum(((y_d - y)/y_u)**2)
    return chi*(1.0/(n - 2.0))


def gaussian_function(x: np.ndarray, params: np.ndarray) -> np.ndarray:
    """
    Gaussian function.
    """
    y = 0.0*x
    a = 0.0
    sigma = 0.0
    mu = 0.0
    for i in range(len(params)//3):
        a = params[3*i]
        mu = params[3*i+1]
        sigma = params[3*i+2]
        y += a*np.exp(-((x - mu)/(np.sqrt(2)*sigma))**2)
    # print(y)
    return y


def get_chi_squared_reduced(interactive_cube: InteractiveCube,
                            param_cube: np.ndarray) -> np.ndarray:
    """
    Get a square of the chi squared reduced values.
    """
    cube_array = interactive_cube.get_array()
    velocity = interactive_cube.velocity
    uncertainties = interactive_cube.get_uncertainties()
    chi2red = np.zeros([cube_array.shape[1], cube_array.shape[2]])
    # print(velocity)
    for i in range(cube_array.shape[1]):
        for j in range(cube_array.shape[2]):
            y_model = gaussian_function(velocity, param_cube[:, i, j])
            if (len(uncertainties.shape) == 2):
                # print(cube_array[:, i, j])
                # print(y_model)
                chi2red[i, j] = chi_squared_red(cube_array[:, i, j], 
                                                uncertainties[i, j], y_model)
            elif (len(uncertainties.shape) == 3):
                chi2red[i, j] = chi_squared_red(cube_array[:, i, j], 
                                                uncertainties[:, i, j], y_model)
    return chi2red




#get_temperature = lambda sigma: m_h1*(1000*sigma)**2/k
# (3/2)kT^2 = 3/2 m_hi sigma^2


if __name__ == "__main__":
    from pathlib import Path
    from astropy.io import fits 
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches
    import platform
    cubes = {}
    import glob
    fits_files = glob.glob("./PROJ_MOSS/*.fits")
    k = 0
    for name in fits_files:
        if k < 2:
            if "PROJ_MOSS" in name:
                print(name)
                hdu = fits.open("%s" % name)
                if platform.system() == 'Windows':
                    name = name.split("\\")[-1]
                else:
                    name = name.split("/")[-1]
            else:
                hdu = fits.open("./PROJ_MOSS/%s" % name)
            name2 = name.replace("-", " ")
            name2 = name2.replace("+", " ")
            strlist = name2.split(" ")
            long, lat, _ = strlist
            long = float(long[6:])
            lat = float(lat)
            cube = hdu[1].data
            square = hdu[2].data
            err_scalar = 0.01
            # TODO
            ierr = err_scalar*np.ones([square.shape[0], square.shape[1]])
            icube = InteractiveCube(cube, hdu[0].header, unc=ierr)
            # print(cube.shape)
            # print(lat)
            # print(long)
            min_lat = lat - 0.55
            max_lat = lat + 0.55
            min_long = long - 0.55
            max_long = long + 0.55
            icube2 = icube.get_slice(np.amin(icube.velocity)*1000.0,
                                    np.amax(icube.velocity)*1000.0, 
                                    min_lat, max_lat,
                                    min_long, max_long)
            try:
                icube2.get_extent()
            except ValueError:
                min_lat = -lat-0.55
                max_lat = -lat+0.55
                icube2 = icube.get_slice(np.amin(icube.velocity)*1000.0,
                                    np.amax(icube.velocity)*1000.0, 
                                    min_lat, max_lat,
                                    min_long, max_long)
            plt.close()
            # print(icube2.x, icube2.y)
            # print(icube2.get_extent())
            fig = plt.figure(dpi=120)
            axes = fig.subplots(nrows=1, ncols=2)
            im0 = axes[0].imshow(icube.get_column_density(), extent=icube.get_extent(), cmap='binary_r')
            im1 = axes[1].imshow(icube2.get_column_density(), extent=icube2.get_extent())
            axes[0].set_title("View of Entire Cube")
            rect = patches.Rectangle((min_long, min_lat), 
                                    1.1, 1.1,linewidth=0.5, 
                                    edgecolor="white" 
                                    ,facecolor='none'
                                    )
            axes[0].add_patch(rect)
            axes[1].set_title("Closer View")
            axes[0].set_xlabel("Galactic Longitude (deg)")
            axes[1].set_xlabel("Galactic Longitude (deg)")
            axes[0].set_ylabel("Galactic Latitude (deg)")
            fig.suptitle("Column Density of %s" % name)
            cb1 = fig.colorbar(im0, ax=axes[0], orientation="horizontal")
            cb2 = fig.colorbar(im1, ax=axes[1], orientation="horizontal")
            cubes[name] = icube2
            plt.show()
            # plt.savefig(name + ".jpg")
            k += 1

    from rohsa_interface import ROHSA

    # Do ROHSA
    ##########

    import platform
    import subprocess
    from time import perf_counter
    run_rohsa = False
    cube_models = {}
    t1 = perf_counter()
    n = 5
    for cube_name in cubes:

        # rohsa = ROHSA(cube, header, './GHIGLS_POLNOR_Tb.fits')

        filename = cube_name + ".dat" #@param
        fileout = cube_name +"_run_0.dat" #@param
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

        core = ROHSA(cubes[cube_name].get_array())            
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
        if run_rohsa:
            if platform.system() != 'Windows':
                subprocess.run(["nohup", "ROHSA", "parameters.txt"])
            else:
                subprocess.run(["wsl", "ROHSA", "parameters.txt"])
            # !wsl nohup ROHSA parameters.txt
        gaussian = core.read_gaussian(fileout) # The parameters of the gaussian.
        model = core.return_result_cube(gaussian=gaussian)
        scale_rohsa_parameters(gaussian, cubes[cube_name].header)
        cube_models[cube_name] = [gaussian, model]
    t2 = perf_counter()
    print("ROHSA took %.1f s for %d cubes." % (t2 - t1, len(cubes)))


    # Plot sigma1 and sigma2 in a scatter plot (x-axis sigma1, y-axis sigma2)
    # How often does the cm stuff occur, and is it more compact spatially?
    # Get constants
    from scipy.constants import k, m_p, m_e
    from data import str_1sigfigs
    import cv2
    params = cv2.SimpleBlobDetector_Params()
    # Change thresholds
    params.minThreshold = 0
    params.maxThreshold = 400
    params.minArea = 5
    detector = cv2.SimpleBlobDetector_create(params)
    m_h1 = m_p + m_e
    plt.style.use('dark_background')


    sigma_small = []
    sigma_large = []
    chis = []
    for cube_name in cubes:

        # Get the sliced cube data that only contains the HVC
        # cube = sliced_cube.get_array()
        gaussian = np.copy(cube_models[cube_name][0])
        model = np.copy(cube_models[cube_name][1])
        sliced_cube = cubes[cube_name]
        header = sliced_cube.header
        
        # err = np.mean(sliced_cube.get_uncertainties())
        err_scalar = 0.005
        plt.imshow(sliced_cube.get_uncertainties())
        plt.show()
        plt.close()

        spectrum = sliced_cube.get_mean_spectrum()
        velocity = sliced_cube.velocity

        # Define gaussian functions
        gauss = lambda x, a, sigma, mu: a*np.exp(-((x-mu)/(np.sqrt(2)*sigma))**2)
        gauss_combined = lambda x, a1, sigma1, mu1, a2, sigma2, mu2: gauss(x, a1, sigma1, mu1) + gauss(x, a2, sigma2, mu2)

        # Kinetic temperature function
        get_temperature = lambda sigma: m_h1*(1000*sigma)**2/k


        # Setup plots
        fig = plt.figure()
        axes = fig.subplots(nrows=2, ncols=1)
        # ax = fig.add_subplot(1, 1, 1)
        axes[0].set_xlim(velocity[0], velocity[-1])
        v = np.linspace(velocity[0], velocity[-1], 500)
        axes[0].set_ylim(np.amin(spectrum) - 0.01, np.amax(spectrum) + 0.01)
        color="white"
        axes[0].scatter(velocity, np.array(spectrum), label="data point", linewidth=0.1, color=color)
        err = np.ones([len(velocity)])*err_scalar
        axes[0].errorbar(velocity, spectrum, yerr=err, fmt='none', label="Uncertainty in the data point", color=color)
        line0, = axes[0].plot(v, gauss(v, 0.150, 7.0, -210), label="gaussian 1: a₁exp(-(v-u₁)²/2σ₁²)", linestyle="--")
        line1, = axes[0].plot(v, gauss(v, 0.02, 8.0, -200), label="gaussian 2: a₂exp(-(v-u₂)²/2σ₂²)", linestyle="--")
        line2, = axes[0].plot(v, v, label="sum of gaussians", linewidth=2)
        axes[0].grid()
        axes[0].set_title("Spectrum (%s)" % cube_name)
        axes[0].set_xlabel("Velocity (km/s)")
        axes[0].set_ylabel("Temperature (K)")
        # ax.legend()
        text = axes[0].text(s="", x=(axes[0].get_xlim()[0] + axes[0].get_xlim()[1])/2.0 + 
                            0.4*np.abs(axes[0].get_xlim()[0] - axes[0].get_xlim()[1]), 
                            y=(axes[0].get_ylim()[0] + axes[0].get_ylim()[1])/2.0)
        gauss_vals = [] 
        roundy=str_1sigfigs
        
        
        a1, mu1, sigma1, a2, mu2, sigma2 = [np.mean(gaussian[i])
                                            for i in range(gaussian.shape[0])]
        
        if sigma1 >= sigma2:
            sigma_large.append(sigma1)
            sigma_small.append(sigma2)
        else:
            sigma_large.append(sigma2)
            sigma_small.append(sigma1)
            
        y1 = gauss(v, a1, sigma1, mu1)
        y2 = gauss(v, a2, sigma2, mu2)
        line0.set_ydata(y1)
        line1.set_ydata(y2)
        line2.set_ydata(y1 + y2)
        ydata = gauss(velocity, a1, sigma1, mu1) + gauss(velocity, a2, sigma2, mu2)

        # chi2_red = chi_squared_red(np.array(spectrum), err, ydata)
        chi2_red = get_chi_squared_reduced(sliced_cube, gaussian)
        # print(chi2_red)
        chi2_red = np.mean(chi2_red)
        axes[1].set_ylim(-1.5*np.amax(np.abs(ydata - np.array(spectrum))),
                        1.5*np.amax(np.abs(ydata - np.array(spectrum))))
        axes[1].scatter(velocity, -ydata + np.array(spectrum))
        axes[1].errorbar(velocity, -ydata + np.array(spectrum), yerr=err, fmt='none')
        axes[1].set_xlabel("Velocity (km/s)")
        axes[1].set_ylabel("Residuals")
        axes[1].set_xlim(velocity[0], velocity[-1])
        axes[1].plot([velocity[0], velocity[-1]], [0.0, 0.0], color='white')
        axes[1].grid()
        print("%s:" % cube_name)
        print("Temperature 1: %.0f K" % get_temperature(sigma1))
        print("Temperature 2: %.0f K" % get_temperature(sigma2))
        print("Chi squared reduced: %.0f\n" % chi2_red)
        chis.append(chi2_red)
        plt.show()
        plt.close()

        # fig = plt.figure()
        # ax = fig.add_subplot(1, 1, 1)
        # i_ , j_ = 5, 6
        # ax.plot(velocity, gaussian_function(velocity, gaussian[:, i_, j_]))
        # ax.plot(velocity, sliced_cube.get_array()[:, i_, j_])
        # ax.set_title("Part of the line")

        
        gaussian = cube_models[cube_name][0]
        sliced_cube = cubes[cube_name]
        square = (np.sqrt(np.pi)*gaussian[0, :, :]/np.sqrt(1.0/gaussian[2, :, :]**2) + 
                np.sqrt(np.pi)*gaussian[3, :, :]/np.sqrt(1.0/gaussian[5, :, :]**2))
        # Make a plot
        fig = plt.figure()
        ax = fig.add_subplot(1, 1, 1)
        ax.set_aspect("equal")
        ax.set_title("Column density" + " (%s)" % cube_name)
        cs = ax.imshow(square, extent=sliced_cube.get_extent())
        cb = fig.colorbar(cs)
        # cb.ax.set_ylabel("???")
        # levels = cb.get_ticks()
        ax.set_xlabel("galactic longitude (deg)")
        ax.set_ylabel("galactic latitude (deg)")
        ax.grid(linestyle="--", linewidth=0.3)
        plt.show()
        plt.close()

        gaussian = cube_models[cube_name][0]
        sliced_cube = cubes[cube_name]
        square1 = np.sqrt(2*np.pi)*gaussian[0, :, :]*gaussian[2, :, :]
        square2 = np.sqrt(2*np.pi)*gaussian[3, :, :]*gaussian[5, :, :]
        square1 = np.array(square1*255.0/np.amax(square1), np.uint8)
        square1 = cv2.bitwise_not(square1)
        print(square1)
        result = detector.detect(square1)
        print(result)
        fig = plt.figure()
        axes = fig.subplots(nrows=1, ncols=2)
        axes[0].set_aspect("equal")
        axes[1].set_aspect("equal")
        fig.suptitle("Column Density of Each Gaussian\n(%s)" % cube_name)
        # axes[0].set_title("Column Density \nof Each Gaussian (%s)" % cube_name)
        cs = axes[0].imshow(square1, extent=sliced_cube.get_extent())
        cb = fig.colorbar(cs, ax=axes[0], orientation="horizontal")
        # cb.ax.set_ylabel("???")
        cs = axes[1].imshow(square2, extent=sliced_cube.get_extent())
        cb = fig.colorbar(cs, ax=axes[1], orientation="horizontal")
        # cb.ax.set_ylabel("???")
        # levels = cb.get_ticks()
        # axes[0].set_xlabel("galactic longitude (deg)")
        axes[0].set_ylabel("galactic latitude (deg)")
        axes[0].grid(linestyle="--", linewidth=0.3)
        axes[1].set_xlabel("galactic longitude (deg)")
        axes[0].set_xlabel("galactic longitude (deg)")
        axes[1].grid(linestyle="--", linewidth=0.3)
        plt.show()
        plt.close()
        
        gaussian = cube_models[cube_name][0]
        sliced_cube = cubes[cube_name]
        square1 = gaussian[2, :, :]
        square2 = gaussian[5, :, :]
        fig = plt.figure()
        axes = fig.subplots(nrows=1, ncols=2)
        # axes[0].set_xlabel("galactic longitude (deg)")
        axes[0].set_xlabel("galactic longitude (deg)")
        axes[1].set_xlabel("galactic longitude (deg)")
        axes[0].set_ylabel("galactic latitude (deg)")
        axes[0].set_aspect("equal")
        axes[1].set_aspect("equal")
        fig.suptitle("Velocity Dispersions (km/s)")
        # axes[0].set_title("Velocity dispersions")
        # axes[1].set_title("Velocity dispersion 2")
        cs1 = axes[0].imshow(square1, extent=sliced_cube.get_extent())
        cb1 = fig.colorbar(cs1, ax=axes[0], orientation="horizontal")
        # cb1.ax.set_ylabel("velocity dispersion (km/s)")
        cs2 = axes[1].imshow(square2, extent=sliced_cube.get_extent())
        cb2 = fig.colorbar(cs2, ax=axes[1], orientation="horizontal")
        # cb2.ax.set_ylabel("velocity dispersion (km/s)")
        plt.show()
        plt.close()
        
        gaussian = cube_models[cube_name][0]
        sliced_cube = cubes[cube_name]
        square1 = gaussian[1, :, :]
        square2 = gaussian[4, :, :]
        fig = plt.figure()
        axes = fig.subplots(nrows=1, ncols=2)
        axes[0].set_xlabel("galactic longitude (deg)")
        axes[1].set_xlabel("galactic longitude (deg)")
        axes[0].set_ylabel("galactic latitude (deg)")
        axes[0].set_aspect("equal")
        axes[1].set_aspect("equal")
        fig.suptitle("Mean Velocities (km/s)")
        # axes[0].set_title("Mean Velocities")
        cs1 = axes[0].imshow(square1, extent=sliced_cube.get_extent())
        cb1 = fig.colorbar(cs1, ax=axes[0], orientation="horizontal")
        # cb1.ax.set_ylabel("Velocity (km/s)")
        cs2 = axes[1].imshow(square2, extent=sliced_cube.get_extent())
        cb2 = fig.colorbar(cs2, ax=axes[1], orientation="horizontal")
        # cb2.ax.set_ylabel("Velocity (km/s)")
        plt.show()
        plt.close()
        
        gaussian = cube_models[cube_name][0]
        sliced_cube = cubes[cube_name]
        fraction = np.zeros([gaussian.shape[1], gaussian.shape[2]])
        for i in range(gaussian.shape[1]):
            for j in range(gaussian.shape[2]):
                if np.abs(sigma1) < 1e-30 or np.abs(sigma2) < 1e-30:
                    fraction = np.nan
                else:
                    sigma1 = gaussian[2, i, j]
                    sigma2 = gaussian[5, i, j]
                    cold_index = 2 if get_temperature(sigma1) < get_temperature(sigma2) else 5
                    warm_index = 2 if get_temperature(sigma1) > get_temperature(sigma2) else 5
                    cold_stuff = np.sqrt(2*np.pi)*gaussian[cold_index-2, i, j]*gaussian[cold_index, i, j]
                    warm_stuff = np.sqrt(2*np.pi)*gaussian[warm_index-2, i, j]*gaussian[warm_index, i, j]
                    fraction[i, j] = cold_stuff/(cold_stuff + warm_stuff)
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.set_title("Cold Matter Fraction")
        ax.set_ylabel("galactic latitude (deg)")
        ax.set_xlabel("galactic longitude (deg)")
        cs = ax.imshow(fraction, extent=sliced_cube.get_extent())
        cb = fig.colorbar(cs, ax=ax)
        cb.ax.set_ylabel("Cold Matter Fraction")
        plt.show()
        plt.close()
        
        print(5*"\n")
        
        # When near the plane, there are interference from the disk.
        
        # Only G297 and G357
        
        # Should have weighted the signals!
        
        # Those clouds that are close to the plane are harder to analyse but may 
        # give better insights.
        
    print(sigma_small)
    print(sigma_large)
