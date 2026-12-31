import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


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
    def __init__(self, original_cube, header, no_plot=False):
        """
        Initializer.

        :param original_cube: the raw NumPy array.
        :param header: the header from the fits file.
        """
        self.cube = original_cube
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
        new_header = header.copy()
        new_header['CRPIX1'] = -index2_min + header['CRPIX1']
        new_header['CRPIX2'] = -index1_min + header['CRPIX2'] 
        new_header['CRPIX3'] = -index0_min + header['CRPIX3'] 
        new_interactive_cube = InteractiveCube(new_cube, new_header, no_plot=True)
        print(new_interactive_cube.get_array().shape)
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
    axes = fig.subplots(nrows=2, ncols=3)
    extent = sliced_cube.get_extent()
    for i in range(0, 3):
        if i == 0:
            axes[0][i].set_title("The Gaussians")
        if i == 1:
            axes[0][i].set_title("Average Velocity")
        if i == 2:
            axes[0][i].set_title("Velocity Dispersion")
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
            cb.ax.set_ylabel("Gaussian Height")
        elif i == 2:
            cb = fig.colorbar(cs, ax=axes[0][i])
            cb.ax.set_ylabel("velocity dispersion (km/s)")
        axes[1][i].set_aspect("equal")
        cs = axes[1][i].imshow(param_cube[i + 3], extent=extent)
        if i == 1:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("mean velocity (km/s)")
        elif i == 0:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("")
        elif i == 2:
            cb = fig.colorbar(cs, ax=axes[1][i])
            cb.ax.set_ylabel("velocity dispersion (km/s)")
    plt.show()
    plt.savefig(fname="plot.png")
    # plt.close()


def get_integral(v1, v2, a, mu, sigma):
    return np.sqrt(2*np.pi*sigma**2)*a


def get_integral2(v1, v2, a1, mu1, sigma1, a2, mu2, sigma2):
    return get_integral(v1, v2, a1, sigma1, mu1) + get_integral(v1, v2, a2, sigma2, mu2)


# get_temperature = lambda sigma: m_h1*(1000*sigma)**2/k


if __name__ == "__main__":
    from pathlib import Path
    from astropy.io import fits 
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches
    fits_files = list(Path("./PROJ_MOSS/").rglob("*.fits"))
    fits_files = [str(f) for f in fits_files]
    fits_files = list(fits_files)
    cubes = {}
    for name in fits_files:
        hdu = fits.open("./%s" % name)
        name = name.split("/")[-1]
        name = name.replace("-", " ")
        name = name.replace("+", " ")
        strlist = name.split(" ")
        long, lat, _ = strlist
        long = float(long[6:])
        lat = float(lat)
        cube = hdu[1].data
        icube = InteractiveCube(cube, hdu[0].header)
        print(cube.shape)
        print(lat)
        print(long)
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
            icube2 = icube.get_slice(np.amin(icube.velocity)*1000.0,
                                np.amax(icube.velocity)*1000.0, 
                                -lat-0.55, -lat+0.55,
                                min_long, max_long)
        # plt.close()
        # print(icube2.x, icube2.y)
        # print(icube2.get_extent())
        fig = plt.figure(dpi=120)
        axes = fig.subplots(nrows=1, ncols=2)
        im0 = axes[0].imshow(icube.get_column_density(), extent=icube.get_extent())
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
        plt.savefig(name + ".jpg")