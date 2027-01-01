import numpy as np


number_types = [int, float, complex, np.int, np.float, np.complex,
                np.float32, np.float64, np.int32, np.int64,
                np.complex64, np.complex128]

array_types = [list, tuple]


class Data:

    def __init__(self,
                 data_points=(), uncertainties=(),
                 title=None, variable=None):

        # Make the type of data_points and uncertainties np.array
        if type(data_points) in number_types:
            data_points = np.array([data_points])
        if type(uncertainties) in number_types:
            uncertainties = np.abs(np.array([uncertainties]))
        if type(data_points) in array_types:
            data_points = np.array(data_points)
        if type(uncertainties) in array_types:
            uncertainties = np.abs(np.array(uncertainties))
            # If the data points are exact
            if len(uncertainties) == 0:
                uncertainties = np.zeros([len(data_points)])

        # Assert if data_points and uncertainties are of the same length
        assert len(data_points) == len(uncertainties), \
            "Data points and their uncertainties must be the same length"

        if data_points.dtype == np.dtype('int32'):
            data_points = data_points.astype('float')

        if uncertainties.dtype == np.dtype('int32'):
            uncertainties = uncertainties.astype('float')

        self.d = data_points
        self.u = uncertainties
        self.name = title
        self.varname = variable

        if not (isinstance(self.name, str) or
                (self.name is None)):
            raise TypeError
        if not (isinstance(self.varname, str) or
                (self.varname is None)):
            raise TypeError

    def __len__(self):
        return len(self.u)

    def __getitem__(self, other):
        return Data(self.d[other], self.u[other])

    def __setitem__(self, key, other):
        if type(other) in array_types:
            assert len(other) == 2
            d, u = other
            self.u[key] = u
            self.d[key] = d
        else:
            return NotImplementedError

    def __str__(self) -> str:
        rep = False
        if not rep:
            string = self.name if self.name is not None else ""
            if self.varname is not None:
                string += " (" + self.varname + ")" + "\n"
            string += "Data Points\tUncertainties\n"
            for i in range(len(self)):
                string += (str(self.d[i]) + "\t\t" + str(self.u[i]) + "\n")
            return string
        else:
            return self.__repr__()

    def __repr__(self) -> str:
        string = self.name if (self.name is not None) else ""
        string += " (" + self.varname + ")" if (
                self.varname is not None) else ""
        string += "\n" if string != "" else ""
        for i in range(len(self)):
            d = self.d[i]
            unc, round_val = str_1sigfigs(self.u[i])
            if (self.u[i]) == 0.:
                string += (str(d) + "\n")
            else:
                if round_val >= 0:
                    d = np.round(d, -round_val)
                    d = int(d)
                    string += (str(d) + "±" + unc + "\n")
                else:
                    string += (str(np.round(d, -round_val)) + "±" + unc + "\n")
        return string[:len(string)-1]

    def __add__(self, other):
        if type(other) in number_types:
            return Data(self.d + other, self.u)
        elif type(self) == type(other):
            if len(other) == 1:
                other.d = other.d*np.ones([len(self)])
                other.u = other.u*np.ones([len(self)])
            return Data(self.d + other.d,
                        np.sqrt(self.u*self.u + other.u*other.u))

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if type(other) in number_types:
            return Data(self.d - other, self.u)
        if len(other) == 1:
            other.d = other.d*np.ones([len(self)])
            other.u = other.u*np.ones([len(self)])
        return Data(self.d - other.d,
                    np.sqrt(self.u*self.u + other.u*other.u))

    def __rsub__(self, other):
        if type(other) in number_types:
            return Data(other-self.d, self.u)
        elif type(self) == type(other):
            if len(other) == 1:
                other.d = other.d*np.ones([len(self)])
                other.u = other.u*np.ones([len(self)])
            return Data(self.d - other.d,
                        np.sqrt(self.u*self.u + other.u*other.u))

    def __neg__(self):
        return Data(-self.d, self.u)

    def __mul__(self, other):
        if type(other) in number_types:
            return Data(self.d*other, self.u*other)
        elif type(self) == type(np.array([])):
            return Data(self.d*other, self.u*other)
        elif type(self) == type(other):
            if len(other) == 1:
                other.d = other.d*np.ones([len(self)])
                other.u = other.u*np.ones([len(self)])
            d = self.d*other.d
            u = np.abs(d)*np.sqrt((self.u/self.d)**2 + (other.u/other.d)**2)
            return Data(d, u)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        if type(other) in number_types:
            return Data(self.d/other, self.u/other)
        elif type(self) == type(other):
            if len(other) == 1:
                other.d = other.d*np.ones([len(self)])
                other.u = other.u*np.ones([len(self)])
            d = self.d/other.d
            u = np.abs(d)*np.sqrt((self.u/self.d)**2 +
                                  (other.u/other.d)**2)
            return Data(d, u)

    def __rtruediv__(self, other):
        if type(other) in number_types:
            return other*self.__pow__(-1)
        else:
            return NotImplementedError

    def __pow__(self, other):
        if type(self.d) == type(other):
            if len(other) == 1:
                raise NotImplementedError
        elif type(other) in number_types:
            d = np.power(self.d, other)
            u = np.abs(d*other)*(self.u/np.abs(self.d))
            return Data(d, u)


def str_1sigfigs(x):

    # Convert x to a string
    chars = str(float(x))

    # Numbers with negative powers
    if np.abs(x) < 1.:

        # This handles numbers such as 0.00021312
        if chars[0] == "0" and chars[1] == ".":

            # The string representation of
            # the number gets split along '.'
            # ex) '0.00021312' -> '0' , '00021312'
            zero, trailing = chars.split('.')

            # print(zero); print(trailing)

            # Find the number of zeroes trailing the decimal
            i = 0  # Number of zeroes trailing the decimal
            is_0 = True
            for char in trailing:
                is_0 = True if (char == "0" and is_0 is True) else False
                i += 1 if (char == "0" and is_0) else 0

            if not is_0:
                y = x*10**(i + 1)
                y = int(np.round(y, 0))

                # This is if the number rounds to the next digit
                if y == 10:
                    if i == 0:  # ie 0.95
                        return '1', 0
                    else:  # ie 0.0096
                        return "0."+(i-1)*"0"+"1", -i
                else:
                    return "0."+i*"0"+str(y), -i-1

            # This is if the number is zero
            else:
                return "0.0", 0

        # This handles numbers such as 3.343e-21
        elif ('e' in chars) and ('-' in chars):
            base, power = chars.split('-')
            y = x*10**(int(power))
            y = int(np.round(y, 0))

            # This is if the number rounds to the next digit
            if y == 10:
                return_string = "1×10^{-" + str(int(power)-1) + "}"
                return return_string, -int(power)+1

            return_string = str(y) + "×10^{-" + str(int(power)) + "}"
            return return_string, -int(power)

    # Numbers with positive powers
    else:

        # This handles numbers such as 7.34e12
        if "e" in chars:
            base, power = chars.split('e')
            y = x*10**(-int(power))
            y = int(np.round(y, 0))

            # This is if the number rounds to the next digit
            if y == 10:
                return "1×10^" + str(int(power) + 1), int(power) + 1

            return str(y) + "×10^" + power[1:], int(power)

        # This handles numbers such as 734.345
        else:
            number = str(int(x))
            size = len(number)
            y = np.round(x, -size + 1)

            # This is if the number rounds to the next digit
            if y == 10 and x < 10:
                return str(np.int(np.round(y, -size))), size

            return str(int(y)), size - 1


def str_val_round(value: float, round_val: int) -> str:
    if round_val < 0:
        rounding_string = r"%." + str(int(-round_val)) + r"f"
        return rounding_string % value
    else:
        np.round(value, round_val)
        return str(int(value))
    
def round_to_unc(value: float, unc: float) -> str:
    round_val = str_1sigfigs(unc)[1]
    if round_val < 0:
        rounding_string = r"%." + str(int(-round_val)) + r"f"
        return rounding_string % value
    else:
        np.round(value, round_val)
        return str(int(value))


def powf(self, n):
    d = np.power(self.d, n)
    u = np.abs(n)*(self.u/np.abs(self.d))
    return Data(d, u)


def average(*datum):
    mean = np.mean(datum)
    stdev = np.std(datum)
    return Data(mean, stdev)


def concatenate(datum):
    d = []
    u = []
    for dat in datum:
        if not isinstance(dat, Data):
            raise TypeError
        d.extend(dat.d)
        u.extend(dat.u)
    d = np.array(d)
    u = np.array(u)
    return Data(d, u)


def exp(x, **kw):
    if isinstance(x, Data):
        return Data(np.exp(x.d), np.abs(np.exp(x.d))*x.u)
    else:
        return np.exp(x, **kw)


def log(x, **kw):
    if isinstance(x, Data):
        return Data(np.log(x.d), np.abs(x.u*x.d))
    else:
        return np.log(x, **kw)

def sqrt(x, **kw):
    if isinstance(x, Data):
        return x**(1.0/2.0)
    else:
        return np.sqrt(x, **kw)


def sin(x, **kw):
    if isinstance(x, Data):
        return Data(np.sin(x.d), np.abs(np.cos(x.d))*x.u)
    else:
        return np.sin(x, **kw)


def cos(x, **kw):
    if isinstance(x, Data):
        return Data(np.cos(x.d), np.abs(-np.sin(x.d))*x.u)
    else:
        return np.cos(x, **kw)


def tan(x, **kw):
    if isinstance(x, Data):
        return Data(np.tan(x.d), np.abs(np.tan(x.d)**2 + 1)*x.u)
    else:
        return np.tan(x, **kw)

def cosh(x, **kw):
    if isinstance(x, Data):
        return Data(np.cosh(x.d), np.abs(x.u*np.sinh(x.d)))
    else:
        return np.cosh(x, **kw)

def sinh(x, **kw):
    if isinstance(x, Data):
        return Data(np.sinh(x.d), np.abs(x.u*np.cosh(x.d)))
    else:
        return np.sinh(x, **kw)

def arcsin(x, **kw):
    if isinstance(x, Data):
        return Data(np.arcsin(x.d),
                    np.abs(x.u/np.sqrt(1 - x.d**2)))
    else:
        return np.arcsin(x, **kw)

def arccos(x, **kw):
    if isinstance(x, Data):
        return Data(np.arccos(x.d),
                    np.abs(x.u/np.sqrt(1 - x.d**2)))
    else:
        return np.arcos(x, **kw)

def arctan(x, **kw):
    if isinstance(x, Data):
        return Data(np.arctan(x.d), np.abs(x.u/(1 + x.d**2)))
    else:
        return np.arctan(x, **kw)


def noise(x: np.ndarray) -> np.ndarray:
    return np.array([2.0*np.random.rand() - 1.0 for _ in range(len(x))])


def chi_squared(yi, y):
    chi = np.sum(((yi.d - y)/yi.u)**2)
    return chi


def chi_squared_red(yi, y):
    n = len(yi.d)
    chi = np.sum(((yi.d - y)/yi.u)**2)
    return chi*(1.0/(n - 2.0))


def residuals(yi, y):
    d = yi.d - y
    return d


def linear_function(x, a, b):
    return a*x + b


def power_function(x, a, b):
    return b*x**a


def exponential_function(x, a, b):
    return b*np.exp(a*x)

