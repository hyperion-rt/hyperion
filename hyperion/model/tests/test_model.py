
import os
import tempfile
import shutil
from copy import deepcopy

import h5py
import numpy as np
import pytest

from .. import Model
from .test_helpers import random_id, get_test_dust, get_realistic_test_dust
from ...grid import CartesianGrid, CylindricalPolarGrid, SphericalPolarGrid, AMRGrid, OctreeGrid
from ...dust import IsotropicDust, SphericalDust

DATA = os.path.join(os.path.dirname(__file__), 'data')


def test_basic(tmpdir):

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_photons(initial=100, imaging=100)
    m.write(tmpdir.join(random_id()).strpath)


def test_noname_nofilename():
    m = Model()
    with pytest.raises(ValueError) as e:
        m.write()
    assert e.value.args[0] == "filename= has not been specified and model has no name"


def test_nogrid(tmpdir):
    m = Model()
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == 'No coordinate grid has been set up'


def test_nophotons(tmpdir):
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == 'Photon numbers not set'


def test_incomplete_photons_1(tmpdir):
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_photons(initial=1)
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == '[n_photons] imaging should bet set'


def test_incomplete_photons_2(tmpdir):
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_photons(imaging=1)
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == '[n_photons] initial should be set since the initial iterations are being computed'


def test_photons_setter_order(tmpdir):
    # The consistency between the number of photons and the other parameters
    # is checked at write time, so the parameters can be set in any order
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_photons(imaging=1, raytracing_sources=1, raytracing_dust=1)
    m.set_raytracing(True)
    m.set_n_initial_iterations(0)
    m.write(tmpdir.join('test.rtin').strpath)


def test_photons_setter_order_inconsistent(tmpdir):
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_raytracing(True)
    m.set_n_photons(initial=1, imaging=1, raytracing_sources=1, raytracing_dust=1)
    m.set_raytracing(False)
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == '[n_photons] raytracing_sources should not be set as raytracing is not being used'


@pytest.mark.parametrize('option', ['pda', 'mrw'])
def test_voronoi_diffusion(tmpdir, option):
    m = Model()
    m.set_voronoi_grid([0.25, 0.75], [0.5, 0.5], [0.5, 0.5])
    m.set_n_photons(initial=1, imaging=1)
    getattr(m, 'set_' + option)(True)
    with pytest.raises(Exception) as e:
        m.write(tmpdir.join('test.rtin').strpath)
    assert e.value.args[0] == '%s is not implemented for Voronoi grids - use set_%s(False) to disable' % (option.upper(), option)


class TestAllGridTypes(object):

    def setup_class(self):

        self.grid = {}

        self.grid['car'] = CartesianGrid([-1., 1.], [-2., 2.], [-3., 3.])
        self.grid['cyl'] = CylindricalPolarGrid([0., 1.], [-1., 1.], [0., 2. * np.pi])
        self.grid['sph'] = SphericalPolarGrid([0., 1.], [0., np.pi], [0., 2. * np.pi])

        self.grid['amr'] = AMRGrid()
        level = self.grid['amr'].add_level()
        grid = level.add_grid()
        grid.xmin, grid.xmax = -1., 1.
        grid.ymin, grid.ymax = -1., 1.
        grid.zmin, grid.zmax = -1., 1.
        grid.nx, grid.ny, grid.nz = 8, 8, 8
        grid.quantities['density'] = [np.ones((8, 8, 8))]

        refined = [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                   0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
        self.grid['oct'] = OctreeGrid(0., 0., 0., 10., 10., 10., np.array(refined).astype(bool))

        # Set up initial densities
        self.density = {}
        self.density['car'] = np.array([[[1.]]])
        self.density['cyl'] = np.array([[[1.]]])
        self.density['sph'] = np.array([[[1.]]])
        self.density['amr'] = self.grid['amr']['density'][0]
        self.density['oct'] = np.ones(len(refined))

        self.dust = get_test_dust()

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_mismatch_density_energy_1(self, grid_type):
        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust)
        with pytest.raises(Exception) as exc:
            m.add_density_grid(self.density[grid_type], self.dust, specific_energy=self.density[grid_type])
        assert exc.value.args[0] == "Cannot add specific energy as it was not added for previous density arrays"

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_mismatch_density_energy_2(self, tmpdir, grid_type):
        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust, specific_energy=self.density[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust)
        m.set_n_photons(initial=100, imaging=100)
        with pytest.raises(Exception) as exc:
            m.write(tmpdir.join(random_id()).strpath)
        assert exc.value.args[0] == "Not all dust lists in the grid have the same size"

    @pytest.mark.requires_hyperion_binaries
    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_add_density(self, tmpdir, grid_type):
        m = Model()
        s = m.add_point_source()
        s.luminosity = 1.
        s.temperature = 5000.
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust)
        m.set_n_photons(initial=100, imaging=100)
        m.write(tmpdir.join(random_id()).strpath)
        m.run(tmpdir.join(random_id()).strpath)

    @pytest.mark.requires_hyperion_binaries
    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_add_density_from_grid(self, tmpdir, grid_type):
        m = Model()
        s = m.add_point_source()
        s.luminosity = 1.
        s.temperature = 5000.
        g = deepcopy(self.grid[grid_type])
        if grid_type != 'amr':
            g['density'] = []
            g['density'].append(self.density[grid_type])
        m.set_grid(g)
        m.add_density_grid(g['density'][0], self.dust)
        m.add_density_grid(g['density'][0], self.dust)
        m.set_n_photons(initial=100, imaging=100)
        m.write(tmpdir.join(random_id()).strpath)
        m.run(tmpdir.join(random_id()).strpath)

    @pytest.mark.requires_hyperion_binaries
    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_density(self, tmpdir, grid_type):
        m = Model()
        s = m.add_point_source()
        s.luminosity = 1.
        s.temperature = 5000.
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust)
        m.add_density_grid(self.density[grid_type], self.dust, merge_if_possible=True)
        m.set_n_photons(initial=100, imaging=100)
        m.write(tmpdir.join(random_id()).strpath)
        m.run(tmpdir.join(random_id()).strpath)


class TestMerge(object):

    def setup_class(self):

        self.grid = {}

        self.grid['car'] = CartesianGrid([-1., 1.], [-2., 2.], [-3., 3.])
        self.grid['cyl'] = CylindricalPolarGrid([0., 1.], [-1., 1.], [0., 2. * np.pi])
        self.grid['sph'] = SphericalPolarGrid([0., 1.], [0., np.pi], [0., 2. * np.pi])

        self.grid['amr'] = AMRGrid()
        level = self.grid['amr'].add_level()
        grid = level.add_grid()
        grid.xmin, grid.xmax = -1., 1.
        grid.ymin, grid.ymax = -1., 1.
        grid.zmin, grid.zmax = -1., 1.
        grid.nx, grid.ny, grid.nz = 8, 8, 8
        grid.quantities['density'] = np.ones((8, 8, 8))

        refined = [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                   0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
        self.grid['oct'] = OctreeGrid(0., 0., 0., 10., 10., 10., np.array(refined).astype(bool))

        # Set up initial densities
        self.density = {}
        self.density['car'] = np.array([[[1.]]])
        self.density['cyl'] = np.array([[[1.]]])
        self.density['sph'] = np.array([[[1.]]])
        self.density['amr'] = self.grid['amr']['density']
        self.density['oct'] = np.ones(len(refined))

        self.tmpdir = tempfile.mkdtemp()

        self.dust1_filename = os.path.join(self.tmpdir, random_id())
        self.dust1 = get_test_dust()
        self.dust1.write(self.dust1_filename)

        self.dust2_filename = os.path.join(self.tmpdir, random_id())
        self.dust2 = get_test_dust()
        self.dust2.write(self.dust2_filename)

        self.dust3_filename = os.path.join(self.tmpdir, random_id())
        self.dust3 = IsotropicDust([3.e9, 3.e16], [0.5, 0.5], [1., 0.5])
        self.dust3.set_lte_emissivities(n_temp=10, temp_min=0.1, temp_max=1600.)
        self.dust3.write(self.dust3_filename)

        # The following dust file does not have emissivities and mean
        # opacities since it has never been written to a file
        self.dust4 = get_test_dust(set_emissivities=False)

    def teardown_class(self):
        shutil.rmtree(self.tmpdir)

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_no(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1_filename)
        m.add_density_grid(self.density[grid_type], self.dust2_filename, merge_if_possible=True)
        assert m.grid.n_dust == 2

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_filename_disabled(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1_filename)
        m.add_density_grid(self.density[grid_type], self.dust1_filename, merge_if_possible=False)
        assert m.grid.n_dust == 2

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_filename(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1_filename)
        m.add_density_grid(self.density[grid_type], self.dust1_filename, merge_if_possible=True)
        assert m.grid.n_dust == 1

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_object_identical(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1)
        m.add_density_grid(self.density[grid_type], self.dust1, merge_if_possible=True)
        assert m.grid.n_dust == 1

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_object_samehash(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1)
        m.add_density_grid(self.density[grid_type], self.dust2, merge_if_possible=True)
        assert m.grid.n_dust == 1

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_object_diffhash(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1)
        m.add_density_grid(self.density[grid_type], self.dust3, merge_if_possible=True)
        assert m.grid.n_dust == 2

    @pytest.mark.parametrize(('grid_type'), ['car', 'sph', 'cyl', 'amr', 'oct'])
    def test_merge_object_incomplete(self, grid_type):

        m = Model()
        m.set_grid(self.grid[grid_type])
        m.add_density_grid(self.density[grid_type], self.dust1)
        m.add_density_grid(self.density[grid_type], self.dust4, merge_if_possible=True)
        assert m.grid.n_dust == 2


@pytest.mark.requires_hyperion_binaries
def test_dust_mix(tmpdir):
    # This is a regression test for a bug which caused the code to crash if
    # isotropic dust and non-isotropic dust were used together.

    iso_dust = get_realistic_test_dust()
    kmh_dust = os.path.join(DATA, 'kmh_lite.hdf5')

    m = Model()

    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])

    s = m.add_point_source()
    s.luminosity = 1.
    s.temperature = 6000.

    m.add_density_grid(np.array([[[1.]]]), kmh_dust)
    m.add_density_grid(np.array([[[1.]]]), iso_dust)

    m.set_n_photons(initial=100000, imaging=0)

    m.write(tmpdir.join(random_id()).strpath)
    m.run(tmpdir.join(random_id()).strpath)


@pytest.mark.requires_hyperion_binaries
def test_voronoi_basics(tmpdir):
    # A test to check the interaction between C++, Fortran and Python,
    # and to test the internal consistency of the Voronoi gridding.

    from ...util.constants import au

    np.random.seed(12343)

    # Generate random points
    N = 1000
    x = np.random.uniform(-100 * au, 100 * au, N)
    y = np.random.uniform(-100 * au, 100 * au, N)
    z = np.random.uniform(-100 * au, 100 * au, N)

    # Set up model
    m = Model()
    m.set_voronoi_grid(x, y, z)
    kmh_dust = SphericalDust(os.path.join(DATA, 'kmh_lite.hdf5'))
    m.add_density_grid(np.repeat(1.e-17, N), kmh_dust)

    # Set up fly-around images
    i = m.add_peeled_images()
    i.set_wavelength_range(1, 900., 1000)
    i.set_viewing_angles(np.repeat(85, 9), np.linspace(0., 60., 10)[:-1])
    i.set_image_limits(-150 * au, 150 * au, -150 * au, 150 * au)
    i.set_image_size(512, 512)

    # We are just simulating a cube with a constant temperature of 20K
    m.set_n_initial_iterations(0)
    m.set_minimum_temperature(20.)

    # Use raytracing for optimal signal-to-noise
    m.set_raytracing(True)
    m.set_n_photons(imaging=0, raytracing_sources=0, raytracing_dust=1e5)

    m.write(tmpdir.join(random_id()).strpath)
    m.run(tmpdir.join(random_id()).strpath)


@pytest.mark.requires_hyperion_binaries
def test_voronoi_sphere_wall(tmpdir):
    # A Voronoi grid bounded by a spherical wall: photons crossing the wall
    # should escape from the grid rather than crashing or being killed.

    import h5py
    from ...util.constants import au
    from .test_propagation import any_photons_killed

    np.random.seed(12343)

    # Generate random points inside a sphere of radius 100 au
    N = 1000
    r = 100 * au * np.random.uniform(0., 1., N) ** (1. / 3.)
    costh = np.random.uniform(-1., 1., N)
    phi = np.random.uniform(0., 2. * np.pi, N)
    sinth = np.sqrt(1. - costh ** 2)
    x = r * sinth * np.cos(phi)
    y = r * sinth * np.sin(phi)
    z = r * costh

    # Set up model
    m = Model()
    m.set_voronoi_grid(x, y, z, wall='sphere', wall_args=(0., 0., 0., 100. * au))
    kmh_dust = SphericalDust(os.path.join(DATA, 'kmh_lite.hdf5'))
    m.add_density_grid(np.repeat(1.e-17, N), kmh_dust)

    i = m.add_peeled_images()
    i.set_wavelength_range(1, 900., 1000)
    i.set_viewing_angles([85.], [30.])
    i.set_image_limits(-150 * au, 150 * au, -150 * au, 150 * au)
    i.set_image_size(64, 64)

    m.set_n_initial_iterations(0)
    m.set_minimum_temperature(20.)

    m.set_raytracing(True)
    m.set_n_photons(imaging=0, raytracing_sources=0, raytracing_dust=1e4)

    m.write(tmpdir.join(random_id()).strpath)
    output_file = tmpdir.join(random_id()).strpath
    m.run(output_file)

    f = h5py.File(output_file, 'r')
    assert not any_photons_killed(f)


def test_dust_changed_nosave(tmpdir):

    kmh_dust = SphericalDust(os.path.join(DATA, 'kmh_lite.hdf5'))
    kmh_dust.set_sublimation_temperature('fast', temperature=1600)

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.add_density_grid(np.array([[[1.]]]), kmh_dust)
    m.set_n_photons(initial=1, imaging=1)
    with pytest.raises(ValueError) as exc:
        m.write(tmpdir.join(random_id()).strpath, copy=False)
    assert exc.value.args[0].startswith('Dust properties have been modified since being read in')


def test_dust_changed_save(tmpdir):

    kmh_dust = SphericalDust(os.path.join(DATA, 'kmh_lite.hdf5'))
    kmh_dust.set_sublimation_temperature('fast', temperature=1600)
    kmh_dust.write(tmpdir.join(random_id()).strpath)

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.add_density_grid(np.array([[[1.]]]), kmh_dust)
    m.set_n_photons(initial=1, imaging=1)
    m.write(tmpdir.join(random_id()).strpath, copy=False)


@pytest.mark.requires_hyperion_binaries
def test_model_minimal(tmpdir):

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_initial_iterations(0)
    m.set_n_photons(imaging=10)
    m.write(tmpdir.join(random_id()).strpath)
    m.run()


def test_run_existing_output(tmpdir):

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_initial_iterations(0)
    m.set_n_photons(imaging=10)
    m.write(tmpdir.join(random_id()).strpath)
    output_file = tmpdir.join(random_id()).strpath
    open(output_file, 'w').close()
    with pytest.raises(OSError) as exc:
        m.run(output_file)
    assert exc.value.args[0] == 'Output file {0} already exists - use overwrite=True to overwrite it'.format(output_file)


@pytest.mark.requires_hyperion_binaries
def test_run_output_to_sys_stdout(tmpdir, capsys):

    # Make sure the output from the code goes through sys.stdout, so that it
    # is shown e.g. in notebook cells

    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.set_n_initial_iterations(0)
    m.set_n_photons(imaging=10)
    m.write(tmpdir.join(random_id()).strpath)
    m.run(tmpdir.join(random_id()).strpath)
    assert 'Hyperion v' in capsys.readouterr().out


def test_binned_forced_first_interaction(tmpdir):

    m = Model()

    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])

    i = m.add_binned_images(sed=True, image=False)
    i.set_wavelength_range(5, 1, 10)
    i.set_viewing_bins(2, 2)

    m.set_n_photons(initial=100, imaging=100)

    with pytest.raises(Exception) as exc:
        m.write(tmpdir.join(random_id()).strpath)
    assert exc.value.args[0] == "can't use binned images with forced first interaction - use set_forced_first_interaction(False) to disable"


def test_monochromatic_energy_threshold_round_trip(tmpdir):
    # Regression test for the threshold being read back with the wrong
    # attribute name and silently reset to the default
    m = Model()
    m.set_monochromatic(True, wavelengths=[1., 2.], energy_threshold=1.e-5)
    f = h5py.File(tmpdir.join(random_id()).strpath, 'w')
    m._write_monochromatic(f)
    m2 = Model()
    m2._read_monochromatic(f)
    f.close()
    assert m2._monochromatic_energy_threshold == 1.e-5


def test_use_image_config_binned(tmpdir):
    # Regression test for binned image configuration never being restored
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.add_density_grid(np.array([[[1.]]]), get_test_dust())
    s = m.add_point_source()
    s.luminosity = 1.
    s.temperature = 6000.
    i = m.add_binned_images(sed=True, image=False)
    i.set_wavelength_range(5, 1, 10)
    i.set_viewing_bins(3, 2)
    m.set_forced_first_interaction(False)
    m.set_n_photons(initial=1, imaging=1)
    filename = tmpdir.join(random_id()).strpath
    m.write(filename)

    m2 = Model()
    m2.use_image_config(filename)
    assert m2.binned_output is not None
    assert m2.binned_output.n_theta == 3
    assert m2.binned_output.n_phi == 2


def wavelength_range_model(wav_min, wav_max, binned=False, extra_dust=None):
    # The test dust covers about 0.01 to 1e5 microns
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.add_density_grid(np.array([[[1.]]]), get_test_dust())
    if extra_dust is not None:
        m.add_density_grid(np.array([[[1.]]]), extra_dust)
    if binned:
        i = m.add_binned_images(sed=True, image=False)
        i.set_viewing_bins(1, 1)
        m.set_forced_first_interaction(False)
    else:
        i = m.add_peeled_images(sed=True, image=False)
        i.set_viewing_angles([45.], [45.])
    i.set_wavelength_range(5, wav_min, wav_max)
    m.set_n_photons(initial=1, imaging=1)
    return m


@pytest.mark.parametrize('binned', [False, True])
def test_wavelength_range_inside_dust(tmpdir, caplog, binned):
    m = wavelength_range_model(0.1, 1.e4, binned=binned)
    m.write(tmpdir.join(random_id()).strpath)
    assert 'wavelength range of the dust' not in caplog.text


@pytest.mark.parametrize('binned', [False, True])
def test_wavelength_range_partial_overlap(tmpdir, caplog, binned):
    m = wavelength_range_model(1.e-3, 10., binned=binned)
    m.write(tmpdir.join(random_id()).strpath)
    assert 'extends outside the wavelength range of the dust optical properties' in caplog.text


@pytest.mark.parametrize('binned', [False, True])
def test_wavelength_range_no_overlap(tmpdir, binned):
    m = wavelength_range_model(1.e6, 1.e7, binned=binned)
    with pytest.raises(ValueError) as exc:
        m.write(tmpdir.join(random_id()).strpath)
    assert 'does not overlap with the wavelength range of the dust optical properties' in exc.value.args[0]


def linked_dust_model(tmpdir, wav_min, wav_max):
    # Model that links to a dust file rather than containing the dust
    # properties, as when the model is written with copy=False
    dust_file = tmpdir.join('dust.hdf5').strpath
    get_test_dust().write(dust_file)
    m = Model()
    m.set_cartesian_grid([-1., 1.], [-1., 1.], [-1., 1.])
    m.add_density_grid(np.array([[[1.]]]), dust_file)
    i = m.add_peeled_images(sed=True, image=False)
    i.set_viewing_angles([45.], [45.])
    i.set_wavelength_range(5, wav_min, wav_max)
    m.set_n_photons(initial=1, imaging=1)
    return m, dust_file


@pytest.mark.skipif(hasattr(os, 'geteuid') and os.geteuid() == 0, reason='file permissions do not apply to root')
def test_wavelength_range_linked_dust_read_only(tmpdir):

    # Regression test for a bug that caused the dust files that a model links
    # to to be opened for writing when checking the wavelength range, which
    # failed if the file could not be opened for writing (and was then
    # silently skipped), and which locked the file, so that other processes
    # reading it at the same time failed.

    m, dust_file = linked_dust_model(tmpdir, 1.e6, 1.e7)
    os.chmod(dust_file, 0o444)
    with pytest.raises(ValueError) as exc:
        m.write(tmpdir.join(random_id()).strpath, copy=False)
    assert 'does not overlap with the wavelength range of the dust optical properties' in exc.value.args[0]


def test_linked_dust_file_not_modified(tmpdir):

    # Writing a model that links to a dust file should not modify the dust
    # file, including its modification time (which would for example cause
    # workflow tools to consider it to have changed)

    m, dust_file = linked_dust_model(tmpdir, 0.1, 1.e4)
    os.utime(dust_file, (1.e9, 1.e9))
    m.write(tmpdir.join(random_id()).strpath, copy=False)
    assert os.path.getmtime(dust_file) == 1.e9


def test_linked_dust_file_not_modified_minimum_temperature(tmpdir):

    # As above, but with a minimum temperature, which requires the dust
    # properties to be read to convert it to a specific energy

    m, dust_file = linked_dust_model(tmpdir, 0.1, 1.e4)
    m.set_minimum_temperature(10.)
    os.utime(dust_file, (1.e9, 1.e9))
    filename = tmpdir.join(random_id()).strpath
    m.write(filename, copy=False)
    assert os.path.getmtime(dust_file) == 1.e9
    with h5py.File(filename, 'r') as f:
        assert f['Grid/Quantities'].attrs['minimum_specific_energy'][0] > 0


@pytest.mark.parametrize('minimum_temperature', [None, 10.])
def test_linked_quantities_file_not_modified(tmpdir, minimum_temperature):

    # Writing a model that uses the dust (and density) of another model with
    # copy=False, so that the whole Dust group is a link to the other model,
    # should not modify the other model

    m, _ = linked_dust_model(tmpdir, 0.1, 1.e4)
    source = tmpdir.join(random_id()).strpath
    m.write(source, copy=True)

    m2 = Model()
    m2.use_geometry(source)
    m2.use_quantities(source, copy=False)
    if minimum_temperature is not None:
        m2.set_minimum_temperature(minimum_temperature)
    m2.set_n_photons(initial=1, imaging=1)
    os.utime(source, (1.e9, 1.e9))
    m2.write(tmpdir.join(random_id()).strpath, copy=False)
    assert os.path.getmtime(source) == 1.e9


def test_wavelength_range_multiple_dust(tmpdir, caplog):
    # The range covered by all dust types is what matters
    dust = IsotropicDust([3.e11, 3.e14], [0.5, 0.5], [1., 1.])
    dust.set_lte_emissivities(n_temp=10, temp_min=0.1, temp_max=1600.)
    m = wavelength_range_model(0.1, 10., extra_dust=dust)
    m.write(tmpdir.join(random_id()).strpath)
    assert 'extends outside the wavelength range of the dust optical properties' in caplog.text
