Advanced settings for peeled images
===================================

Peeloff origin
--------------

First, it is possible to change the origin relative to which the
peeling-off, and therefore the image extent, are defined. This is set to
``(0., 0., 0.)`` by default, but you can change it using::

    image.set_peeloff_origin((x, y, z))

where ``x``, ``y``, and ``z`` are floating-point values giving the cartesian
coordinates of the peeloff origin. This can be used for example when doing
radiative transfer calculations on a simulation, in order to create images
centered on different sources.

Inside observers
----------------

It is also possible to specify that the images should be calculated from the
point of view of an observer that is inside the coordinate grid, rather than
at infinity. For example, if you are calculating a model of the Milky-Way
Galaxy, you could place yourself at the position of the Sun using::

    from hyperion.util.constants import kpc
    image.set_inside_observer((8.5 * kpc, 0., 0.))

Note that in this case, the peeloff origin cannot be set, and the image
limits, rather than being in cm, should be given in degrees on the sky. Note
also that, like sky coordinates, the x range of the image limits should be
inverted. For example::

    image.set_image_limits(65., -65., -1., 1.)

will produce an image going from l=65 to l=-65, and from b=-1 to b=1. Note
that only images (not SEDs) can be computed for inside observers.

Image depth
-----------

Finally, it is possible to restrict the depth along the line of sight from
which photons should be included, with the default being::

    image.set_depth(-np.inf, np.inf)

The minimum and maximum depth are measured in cm. For standard images, the
depth is taken relative to the plane passing through the origin of the
peeling-off. For images calculated for an observer inside the grid, the
default is::

    image.set_depth(0., np.inf)

where the depth is measured relative and away from the observer.

Only emission and scattering events inside the depth range are included in
the image. By default, the optical depth used to calculate the peeling off is
then only integrated up to the minimum depth, so that the material outside the
depth range does not contribute to the extinction either, as if the model only
consisted of the material in the slab considered. This is useful for example
to compute images of a slab of material taken from a spherical model, to avoid
spherical geometrical effects. If the material between the slab and the
observer should instead be treated as foreground material, the optical depth
can be integrated all the way to the observer (or to the edge of the grid for
observers outside the grid) with::

    image.set_depth(d_min, d_max, foreground_extinction=True)
