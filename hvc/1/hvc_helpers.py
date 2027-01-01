import numpy as np
import matplotlib.pyplot as plt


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


class InteractiveCube:
    
    def __init__(self, original_cube, header):
        self.cube = original_cube
        self.figure = plt.figure()
        self.header = header
        ax = self.figure.add_subplot(1, 1, 1)
        ax.set_aspect('equal')

    def get_array(self):
        """
        Get the numpy array of the data.
        """
        return self.cube
        
    def get_slice(self, min_v, max_v, min_y, max_y, min_x, max_x):
        """
        Get a slice the cube using velocity, y, and x to specify the slice.
        """
        header = self.header
        index0_min = self.value_to_index(min_v, 
                                         header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        index0_max = self.value_to_index(max_v, 
                                         header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        index1_min = self.value_to_index(min_y, 
                                         header['CDELT2'], header['CRPIX2'], header['CRVAL2'])
        index1_max = self.value_to_index(max_y, 
                                         header['CDELT2'], header['CRPIX2'], header['CRVAL2'])
        index2_min = self.value_to_index(min_x, 
                                         header['CDELT1'], header['CRPIX1'], header['CRVAL1'])
        index2_max = self.value_to_index(max_x, 
                                         header['CDELT1'], header['CRPIX1'], header['CRVAL1'])
        return self.get_index_sice(index0_min, index0_max, 
                                   index1_min, index1_max, 
                                   index2_min, index2_max)
        
    def get_index_sice(self, index0_min, index0_max, 
                       index1_min, index1_max, 
                       index2_min, index2_max):
        """
        Get a slice of the cube using array indices.
        """
        header = self.header
        cube = self.cube
        if index0_min > index0_max:
            index0_min, index0_max = index0_max, index0_min
        new_cube = cube[index0_min: index0_max, 
                        index1_min: index1_max,
                        index2_min: index2_max]
        new_header = header.copy()
        new_header['CRPIX1'] = -index2_min + header['CRPIX1']
        new_header['CRPIX2'] = -index1_min + header['CRPIX2'] 
        new_header['CRPIX3'] = -index0_min + header['CRPIX3'] 
        new_interactive_cube = InteractiveCube(new_cube, new_header)
        print(self == new_interactive_cube)
        return new_interactive_cube

    def index_to_value(self, index, cdelt, crpix, crval):
        """
        Using the CDELT, CRPIX , and CRVAL values defined in the fits file header,
        transform a pixel location into a value, such as turning index 10 into -100 m/s.
        """
        return cdelt*(index - crpix) + crval

    def value_to_index(self, value, cdelt, crpix, crval):
        """
        Using the CDELT, CRPIX , and CRVAL values defined in the fits file header,
        transform a value into a pixel, such as turning -100 m/s into index 10.
        """
        return int((value - crval)/cdelt + crpix)
    
    def setup_plot(self, initial_index=0):
        plt.ioff()
        header = self.header
        # TODO: there may be an error here.
        max_x = np.size(self.cube, 2) - 1
        max_y = np.size(self.cube, 1) - 1
        left = self.index_to_value(0, header['CDELT1'], 
                                   header['CRPIX1'], header['CRVAL1'])
        right = self.index_to_value(max_x, header['CDELT1'], 
                                    header['CRPIX1'], header['CRVAL1'])
        bottom = self.index_to_value(max_y, header['CDELT2'], 
                                  header['CRPIX2'], header['CRVAL2'])
        top =self.index_to_value(0, header['CDELT2'], 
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
    
    def interact_velocity(self, velocity):
        """
        Plot a velocity slice of the cube.
        This method is used by the ipython widgets interact.
        """
        cube = self.cube
        header = self.header
        index = self.value_to_index(velocity, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
        if 0 <= index < np.size(self.cube, 0):
            self.image.set_data(cube[index])
        velocity = self.index_to_value(index, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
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
        velocity = self.index_to_value(index, header['CDELT3'], header['CRPIX3'], header['CRVAL3'])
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
        return self.index_to_value(x, header['CDELT1'], header['CRPIX1'], header['CRVAL1'])

    @property
    def y(self) -> np.ndarray:
        """
        Get the properly scaled y values, i.e. the one with 2 in the header.
        """
        y = np.arange(0, np.size(self.cube, 1), 1)
        header = self.header
        return self.index_to_value(y, header['CDELT2'], header['CRPIX2'], header['CRVAL2'])
