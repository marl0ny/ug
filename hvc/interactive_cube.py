# You may need to run this cell twice
import matplotlib.pyplot as plt
import numpy as np

class InteractiveCube:
    
    def __init__(self, original_cube, header):
        self.cube = original_cube
        self.figure = plt.figure()
        self.header = header
        ax = self.figure.add_subplot(1, 1, 1)
        ax.set_aspect('equal')

    def get_array(self):
        return self.cube
        
    def get_slice(self, min_v, max_v, min_y, max_y, min_x, max_x):
        header = self.header
        index0_min = int(min_v/header['CDELT3'] + header['CRPIX3'])
        index0_max = int(max_v/header['CDELT3'] + header['CRPIX3'])
        index1_min = int(min_y/header['CDELT2'] + header['CRPIX2'])
        index1_max = int(max_y/header['CDELT2'] + header['CRPIX2'])
        index2_min = int((min_x - header['CRVAL1'])/header['CDELT1'] + header['CRPIX1'])
        index2_max = int((max_x - header['CRVAL1'])/header['CDELT1'] + header['CRPIX1'])
        return self.get_index_sice(index0_min, index0_max, 
                                   index1_min, index1_max, 
                                   index2_min, index2_max)
        
    def get_index_sice(self, index0_min, index0_max, 
                       index1_min, index1_max, 
                       index2_min, index2_max):
        header = self.header
        cube = self.cube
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
        return cdelt*(index - crpix) + crval

    def value_to_index(self, value, cdelt, crpix, crval):
        return (value - crval)/cdelt + crpix
    
    def setup_plot(self, initial_index=0):
        header = self.header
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
        """
        left = header['CDELT1']*(0 - header['CRPIX1']) + header['CRVAL1']
        right = header['CDELT1']*(max_x - header['CRPIX1']) + header['CRVAL1']
        bottom = header['CDELT2']*(max_y - header['CRPIX2'])
        top = header['CDELT2']*(0 - header['CRPIX2'])
        """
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
    
    def interact_velocity(self, velocity):
        cube = self.cube
        header = self.header
        index = int(velocity/header['CDELT3'] + header['CRPIX3'])
        if 0 <= index < np.size(self.cube, 0):
            self.image.set_data(cube[index])
        velocity = header['CDELT3']*(index - header['CRPIX3'])
        self.text.set_text("v=%.0f %s" % (velocity, header['CUNIT3']))
        plt.draw()
        
    def interact_velocity_index(self, index):
        if 0 <= index < np.size(self.cube, 0):
            self.image.set_data(self.cube[index])
        velocity = self.header['CDELT3']*(index - self.header['CRPIX3'])
        self.text.set_text("v=%.0f %s" % (velocity, self.header['CUNIT3']))
        plt.draw() 
