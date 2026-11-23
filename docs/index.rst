.. GBS documentation master file, created by
   sphinx-quickstart on Thu Dec 17 12:02:18 2020.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to GBS's documentation!
===============================

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   sources/geometry/index
   sources/brep/index
   sources/examples/index



Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`


Docs
====

.. doxygenfile:: bscbuild.h
   :project: GBS

.. doxygenfile:: bssurf.h
   :project: GBS

.. doxygenfile:: bscurve.h
   :project: GBS

Exact elementary geometry
=========================

.. doxygenfile:: bselementary.h
   :project: GBS

.. doxygenfile:: primitives.h
   :project: GBS

Intersections (gbs/intersect)
=============================

Design: ``docs/sources/design/brep_palier2.md`` (stage 2 of the BREP kernel) and the
architecture notes ``docs/sources/design/brep2_pr01_intersect_curves.md`` and following.
Stage 2 bis (limits of stage 2 lifted): ``docs/sources/design/brep_palier2bis.md`` and the
architecture notes ``docs/sources/design/brep2b_pr01_contacts.md`` and following.
Closest points by Newton's method (extrema, removal of NLopt): ``docs/sources/design/nlopt_removal.md``
and the architecture notes ``docs/sources/design/nlopt_pr01_extrema.md`` and following.

.. doxygenfile:: projection.h
   :project: GBS

Minimization without derivatives in a box (Nelder-Mead): ``docs/sources/design/nelder_mead.md``.

.. doxygenfile:: minimize.h
   :project: GBS

Base functions (JSON read exactly, files written atomically, the normal of a surface, ``make_range``):
``docs/sources/design/base_utilities.md``.

Knot cleanup at export (STEP, IGES): ``docs/sources/design/export_knot_cleanup.md``.

.. doxygenfile:: bssanalysis.h
   :project: GBS

.. doxygenfile:: curves.h
   :project: GBS

.. doxygenfile:: surface_surface.h
   :project: GBS

.. doxygenfile:: analytic_surfaces.h
   :project: GBS

.. doxygenfile:: marching.h
   :project: GBS

.. doxygenfile:: intersection_curve.h
   :project: GBS

.. doxygenfile:: curve_surface.h
   :project: GBS

.. doxygenfile:: curve_pieces.h
   :project: GBS

.. doxygenfile:: surface_pieces.h
   :project: GBS

.. doxygenfile:: polynomial.h
   :project: GBS

.. doxygenfile:: box.h
   :project: GBS
