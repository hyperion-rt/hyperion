
import string
import random
import os
import shutil
import sys
import tempfile
from contextlib import contextmanager

import h5py
import numpy as np

from .constants import h, c, k

MAX_FLOAT = np.log(np.finfo('d').max)


def random_id(length=32):
    return ''.join(random.sample(string.ascii_letters + string.digits, length))


def virtual_file():
    return h5py.File(random_id(), driver='core', backing_store=False, mode='w')


def str2bool(value):
    return value.lower()[0:1].decode('ascii') == 'y'


def bool2str(value):
    return np.bytes_('yes'.encode('utf-8')) if value else np.bytes_('no'.encode('utf-8'))


def as_str(value):
    if isinstance(value, bytes):
        return value.decode('utf-8')
    else:
        return value


def link_or_copy(group, name, link, copy, absolute_paths=False):
    '''
    Link or copy a dataset or group

    Parameters
    ----------
    group : h5py.Group
        The group to create the link, dataset, or group in
    name : str
        The name of the link, dataset, or group in the new file
    link : h5py.ExternalLink
        A link to the group or dataset to include
    copy : bool
        Whether to copy or link to the dataset
    absolute_paths : bool
        If copy=False, then if absolute_paths is True, absolute filenames
        are used in the link, otherwise the path relative to the file is used.
    '''
    if copy:
        f = h5py.File(link.filename, 'r')
        f.copy(link.path, group, name=name)
        f.close()
    else:
        if absolute_paths:
            group[name] = h5py.ExternalLink(os.path.abspath(link.filename), link.path)
        else:
            group[name] = h5py.ExternalLink(os.path.relpath(link.filename, os.path.dirname(group.file.filename)), link.path)


@contextmanager
def open_read_only(group, name):
    '''
    Access a group or dataset that may be an external link, without opening
    the linked file for writing.

    Following an external link from a file that is open for writing opens the
    linked file for writing too, which locks it (so that other processes
    reading it at the same time fail) and changes its modification time. If
    the item is an external link, the linked file is instead opened in
    read-only mode (any links followed from it are then also opened in
    read-only mode).

    Parameters
    ----------
    group : h5py.Group
        The group containing the item
    name : str
        The name of the item in the group
    '''
    link = group.get(name, getlink=True)
    if isinstance(link, h5py.ExternalLink):
        # Relative paths in links are relative to the file containing the link
        path = os.path.join(os.path.dirname(os.path.abspath(group.file.filename)), link.filename)
        with h5py.File(path, 'r') as f:
            yield f[link.path]
    else:
        yield group[name]


class FreezableClass(object):

    _frozen = False
    _final = False

    def __init__(self):
        super(FreezableClass, self).__init__()

    def _freeze(self):
        object.__setattr__(self, '_frozen', True)

    def _finalize(self):
        object.__setattr__(self, '_final', True)

    def isfrozen(self):
        return self._frozen

    def isfinal(self):
        return self._final

    def __setattr__(self, key, value):
        if self._final:
            raise Exception("Attribute %s can no longer be changed" % key)
        if '_attributes' not in self.__dict__:
            object.__setattr__(self, '_attributes', set())
        if self._frozen and not key in self._attributes:
            raise AttributeError("Attribute %s does not exist" % key)
        self._attributes.add(key)
        object.__setattr__(self, key, value)


def planck_nu_range(tmin, tmax=None):

    # Set constant for Wien displacement law
    alpha = 2.821439

    # Find peak frequencies for lower and upper temperature
    nu_peak_min = alpha / h * k * tmin
    if tmax is None:
        nu_peak_max = alpha / h * k * tmin
    else:
        nu_peak_max = alpha / h * k * tmax

    # Find frequency range if we want to go below 1 thousandth of the Planck
    # function peak

    nu_min = np.log10(nu_peak_min / 100.)
    nu_max = np.log10(nu_peak_max * 10.)

    # If we use at least 100 frequencies per order of magnitude of frequency
    # then we will achieve differences around 2% flux-to-flux

    n_nu = int((nu_max - nu_min) * 100.)

    return np.logspace(nu_min, nu_max, n_nu)


def nu_common(nu1, nu2):

    # Combine frequency lists/arrays and sort
    nu_common = np.hstack([nu1, nu2])
    nu_common.sort()

    # Remove unique elements (can't just use np.unique because also want
    # to remove very close values)
    keep = (nu_common[1:] - nu_common[:-1]) / nu_common[:-1] > 1.e-10
    keep = np.hstack([keep, True])
    nu_common = nu_common[keep]

    # Return common frequency range
    return nu_common


class extrap1d_log10(object):

    def __init__(self, x, y):

        self.x = np.log10(x)
        self.y = np.log10(y)

    def __call__(self, x):

        xval = np.log10(x)

        if self.x[-1] > self.x[0]:
            top = xval > self.x[-1]
            bot = xval < self.x[0]
        else:
            top = xval < self.x[-1]
            bot = xval > self.x[0]

        if type(xval) == np.ndarray:

            yval = np.zeros(xval.shape)

            yval[top] = 10. ** (self.y[-1] + (xval[top] - self.x[-1]) * (self.y[-1] - self.y[-2]) / (self.x[-1] - self.x[-2]))
            yval[bot] = 10. ** (self.y[0] + (xval[bot] - self.x[0]) * (self.y[0] - self.y[1]) / (self.x[0] - self.x[1]))

        else:

            if top:
                yval = 10. ** (self.y[-1] + (xval - self.x[-1]) * (self.y[-1] - self.y[-2]) / (self.x[-1] - self.x[-2]))
            elif bot:
                yval = 10. ** (self.y[0] + (xval - self.x[0]) * (self.y[0] - self.y[1]) / (self.x[0] - self.x[1]))
            else:
                raise Exception("xval should lie outside x array")

        return yval


def B_nu(nu, T):
    x = h * nu / k / T
    f = np.zeros(nu.shape)

    main = (1.e-8 <= x) & (x < MAX_FLOAT)
    f[main] = 2. * h * nu[main] ** 3. / c ** 2. / (np.exp(x[main]) - 1.)

    small = x < 1.e-8
    f[small] = 2. * h * nu[small] ** 3. / c ** 2. / x[small]

    return f


def dB_nu_dT(nu, T):

    b = B_nu(nu, T)

    x = h * nu / k / T
    f = np.zeros(nu.shape)

    main = x >= 1.e-14
    f[main] = x[main] / T / (1 - np.exp(-x[main])) * b[main]

    small = x < 1e-14
    f[small] = b[small] / T

    return f


def filename2hdf5(filename):

    ext = os.path.splitext(filename)[1]
    if ext in ['.par', '.dat', '.txt', '.ascii']:
        return filename.replace(ext, '.hdf5')
    else:
        raise Exception("Unknown extension: %s" % ext)


def create_dir(dir_name):
    delete_dir(dir_name)
    os.mkdir(dir_name)


def delete_dir(dir_name):

    if os.path.exists(dir_name):
        reply = raw_input("Delete directory %s? [y/[n]] " % dir_name)
        if reply == 'y':
            shutil.rmtree(dir_name)
        else:
            print("Aborting...")
            sys.exit()


def delete_file(file_name):

    if os.path.exists(file_name):
        reply = raw_input("Delete file %s? [y/[n]] " % file_name)
        if reply == 'y':
            os.remove(file_name)
        else:
            print("Aborting...")
            sys.exit()


def is_numpy_array(variable):
    return issubclass(variable.__class__, (np.ndarray,
                                           np.recarray,
                                           np.ma.core.MaskedArray))


def monotonically_increasing(array):
    for i in range(len(array) - 1):
        if not array[i + 1] > array[i]:
            return False
    return True


try:
    asstr = np.compat.asstr
except AttributeError:  # For Numpy 1.4.1
    if sys.version_info[0] >= 3:
        def asstr(s):
            if isinstance(s, bytes):
                return s.decode('latin1')
            return str(s)
    else:
        asstr = str
