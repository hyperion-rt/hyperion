
import os
import tempfile

import numpy as np
import pytest

from .. import Model
from ...grid import AMRGrid
from ...util.functions import random_id
from .test_helpers import get_test_dust


@pytest.mark.requires_hyperion_binaries
def test_amr_source_outside_grid():
    # Regression test: for AMR grids, a photon emitted at a position outside
    # all level 1 grids used to index grids(-1) (undefined behavior, in
    # practice a segmentation fault). find_cell now returns invalid_cell, so
    # the run stops with a controlled, informative error instead.

    amr = AMRGrid()
    level = amr.add_level()
    grid = level.add_grid()
    grid.xmin, grid.xmax = -1., 1.
    grid.ymin, grid.ymax = -1., 1.
    grid.zmin, grid.zmax = -1., 1.
    grid.nx = grid.ny = grid.nz = 4
    grid.quantities['density'] = np.ones((4, 4, 4)) * 1.e-30

    m = Model()
    m.set_grid(amr)
    m.add_density_grid(amr['density'], get_test_dust())

    s = m.add_point_source()
    s.position = (2., 0., 0.)      # outside the level 1 grid
    s.luminosity = 1.
    s.temperature = 6000.

    m.set_n_initial_iterations(1)
    m.set_n_photons(initial=100, imaging=0)

    tmpdir = tempfile.mkdtemp()
    m.write(os.path.join(tmpdir, random_id()))
    logfile = os.path.join(tmpdir, 'log')

    with pytest.raises(SystemExit):
        m.run(os.path.join(tmpdir, 'out.rtout'), logfile=logfile)

    # The run should have failed through the controlled error path (with the
    # warning from find_cell and the explanatory error from emit), not
    # through a crash.
    log = open(logfile).read()
    assert 'photon not in any level 1 grid' in log
    assert 'not emitted inside a cell' in log



@pytest.mark.requires_hyperion_binaries
def test_amr_raytracing_cell_outside_level1():
    # Regression test: for AMR grids where a level 2 grid lies outside all
    # level 1 grids, thermal photons emitted from that grid during raytracing
    # cannot be placed in a cell when peeled off. place_in_cell kills them,
    # but they used to be propagated to the observer anyway, which indexed
    # invalid grid levels (in practice a segmentation fault).

    amr = AMRGrid()

    level = amr.add_level()
    grid = level.add_grid()
    grid.xmin, grid.xmax = -1., 1.
    grid.ymin, grid.ymax = -1., 1.
    grid.zmin, grid.zmax = -1., 1.
    grid.nx = grid.ny = grid.nz = 4
    grid.quantities['density'] = np.ones((4, 4, 4)) * 1.e-30
    grid.quantities['specific_energy'] = np.ones((4, 4, 4))

    level = amr.add_level()
    grid = level.add_grid()
    grid.xmin, grid.xmax = 2., 3.   # outside the level 1 grid
    grid.ymin, grid.ymax = -1., 1.
    grid.zmin, grid.zmax = -1., 1.
    grid.nx, grid.ny, grid.nz = 4, 8, 8
    grid.quantities['density'] = np.ones((8, 8, 4)) * 1.e-30
    grid.quantities['specific_energy'] = np.ones((8, 8, 4))

    m = Model()
    m.set_grid(amr)
    m.add_density_grid(amr['density'], get_test_dust(),
                       specific_energy=amr['specific_energy'])

    m.set_n_initial_iterations(0)
    m.set_raytracing(True)
    m.set_n_photons(imaging=0, raytracing_sources=0, raytracing_dust=1000)

    i = m.add_peeled_images(sed=True, image=False)
    i.set_viewing_angles([45.], [45.])
    i.set_wavelength_range(5, 1., 100.)

    tmpdir = tempfile.mkdtemp()
    m.write(os.path.join(tmpdir, random_id()))
    logfile = os.path.join(tmpdir, 'log')

    # The run should complete, with the photons that could not be placed in
    # a cell killed with a warning
    m.run(os.path.join(tmpdir, 'out.rtout'), logfile=logfile)

    log = open(logfile).read()
    assert 'place_in_cell failed - killing' in log

@pytest.mark.requires_hyperion_binaries
def test_theta_wall_viewing_angle():
    # Regression test for the theta cone wall "riding" condition: peeloff
    # rays whose direction has exactly the same polar angle as a theta wall
    # (e.g. an observer at 60 degrees with a wall at 60 degrees) but a
    # different azimuth used to be frozen on the wall when crossing it, and
    # were then killed, so the SED at that exact viewing angle collapsed to
    # zero. The source position and observer azimuth here are chosen so that
    # every direct peeloff ray at 60 degrees crosses the 60 degree cone.

    m = Model()
    r = np.array([0., 0.5, 1.0])
    t = np.array([0., np.radians(60.), np.pi])   # theta wall exactly at 60 deg
    p = np.array([0., 2. * np.pi])
    m.set_spherical_polar_grid(r, t, p)
    m.add_density_grid(np.ones((1, 2, 2)) * 1.e-8, get_test_dust())

    s = m.add_point_source()
    s.position = (0.3, 0., 0.05)    # equator side of the cone, azimuth 0
    s.luminosity = 1.
    s.temperature = 6000.

    sed = m.add_peeled_images(sed=True, image=False)
    # opposing azimuth ensures the peeloff rays cross the cone
    sed.set_viewing_angles([59., 60., 61.], [170., 170., 170.])
    sed.set_wavelength_range(10, 0.1, 100.)

    m.set_n_initial_iterations(0)
    # check the cell consistency at every step so that mis-binned photons
    # cannot go unnoticed
    m.set_propagation_check_frequency(1.)
    m.set_n_photons(imaging=5000)

    tmpdir = tempfile.mkdtemp()
    m.write(os.path.join(tmpdir, random_id()))
    mo = m.run(os.path.join(tmpdir, 'out.rtout'))

    wav, nufnu = mo.get_sed()
    nufnu = np.array(nufnu)
    tot = np.array([np.nansum(nufnu[i]) for i in range(3)])

    # all three flux totals should be positive and essentially identical:
    # the model is optically thin, so nothing special may happen at the
    # viewing angle that exactly matches the theta wall
    assert np.all(tot > 0.)
    np.testing.assert_allclose(tot[1], 0.5 * (tot[0] + tot[2]), rtol=0.1)


@pytest.mark.requires_hyperion_binaries
@pytest.mark.parametrize('grid_type', ['cylindrical', 'spherical'])
def test_peeloff_through_zero_radius_inner_wall(tmpdir, grid_type):
    # A point source sits at x=0.55 in a purely-absorbing cylinder or sphere
    # of radius 1 with an optical depth of 1 per unit length, and is observed
    # along the -x direction, so that the peeled photons pass through the
    # axis or the origin, where the innermost cell has an inner wall of
    # radius zero. Previously, this wall was found to be intersected, so the
    # photons were considered to leave the grid there, and the optical depth
    # was only integrated up to it (0.55) rather than to the edge of the grid
    # on the other side (1.55).
    from ...dust import IsotropicDust

    def flux(with_dust):
        m = Model()
        if grid_type == 'cylindrical':
            m.set_cylindrical_polar_grid(np.linspace(0., 1., 11), [-1., 1.], [0., 2. * np.pi])
        else:
            m.set_spherical_polar_grid(np.linspace(0., 1., 11), [0., np.pi], [0., 2. * np.pi])
        dust = IsotropicDust([3.e9, 3.e16], [0., 0.], [1., 1.])
        dust.set_lte_emissivities(n_temp=10, temp_min=0.1, temp_max=1.e4)
        m.add_density_grid(np.ones((1, 1, 10)) * (1. if with_dust else 0.), dust)
        s = m.add_point_source()
        s.luminosity = 1.
        s.temperature = 6000.
        s.position = (0.55, 0., 0.)
        i = m.add_peeled_images(sed=True, image=False)
        i.set_viewing_angles([90.], [180.])
        i.set_track_origin('basic')
        m.set_n_initial_iterations(0)
        m.set_monochromatic(True, wavelengths=[1.])
        m.set_n_photons(imaging_sources=100, imaging_dust=0)
        m.write(tmpdir.join(random_id()).strpath)
        out = m.run(tmpdir.join(random_id()).strpath)
        return out.get_sed(component='source_emit').val[0, 0, 0]

    ratio = flux(with_dust=True) / flux(with_dust=False)
    np.testing.assert_allclose(ratio, np.exp(-1.55), rtol=1e-10)
