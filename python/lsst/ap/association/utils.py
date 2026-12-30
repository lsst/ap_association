# This file is part of ap_association.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Utilities for working with the APDB.
"""
__all__ = ("getMidpointFromTimespan", "makeEmptyForcedSourceTable", "getRegion", "paddedRegion",
           "readSchemaFromApdb", "readMpcOrbitsSchema", "getAcceptedTrails",
           "getFilterExemptTrails")


import math

import felis.datamodel
import numpy as np
import pandas as pd

from lsst.daf.butler import Timespan
from lsst.dax.apdb import Apdb, ApdbTables, schema_model
import lsst.geom
import lsst.sphgeom

from lsst.pipe.tasks.schemaUtils import convertDataFrameToSdmSchema, readSdmSchemaFile


def readSchemaFromApdb(apdb: Apdb) -> dict[str, schema_model.Table | None]:
    """Extract the schema from an APDB instance.

    Parameters
    ----------
    apdb : `lsst.dax.apdb.Apdb`
        AP database connection object.

    Returns
    -------
    schemaTable : dict[str, schema_model.Table | None]
        A dict of the schemas in the given table defined in the specified file.
    """
    return {table.table_name(): apdb.tableDef(table) for table in ApdbTables}


def readMpcOrbitsSchema(apdb: Apdb) -> felis.datamodel.Table | None:
    """Read the ``mpc_orbits`` table schema from the schema file of an APDB.

    This needs a special read function, since the APDB does not store
    ``mpc_orbits`` and `readSchemaFromApdb` can't return it.

    Parameters
    ----------
    apdb : `lsst.dax.apdb.Apdb`
        AP database connection object.

    Returns
    -------
    table : `felis.datamodel.Table` or `None`
        Schema of the ``mpc_orbits`` table, or `None` if the APDB schema file
        does not define it.
    """
    return readSdmSchemaFile(apdb.getConfig().schema_file).get("mpc_orbits")


def getMidpointFromTimespan(timespan, allowUnbounded=True):
    """Safely retrieve the midpoint in TAI from a Timespan.

    Parameters
    ----------
    timespan : `lsst.daf.butler.Timespan` of `astropy.time.Time`
        A Timespan centered on the midpoint of a visit.
    allowUnbounded : `bool`, optional
        If set, return the start or end of an unbounded timespan.

    Returns
    -------
    midpoint : `astropy.time.Time`
        The midpoint of the timespan.

    Raises
    ------
    ValueError
        Raised if either the start or end of the timespan is None, and
        ``allowUnbounded`` is not set.
    ValueError
        Raised if the timespan is empty.
    """
    if (timespan.begin == Timespan.EMPTY) or (timespan.begin == Timespan.EMPTY):
        raise ValueError("Cannot compute midpoint: EMPTY Timespan.")

    try:
        interval = timespan.end - timespan.begin
        return (timespan.begin + interval/2).tai
    except TypeError as e:
        if allowUnbounded:
            if timespan.end is not None:
                return timespan.end.tai
            elif timespan.begin is not None:
                return timespan.begin.tai
            else:
                raise ValueError("Cannot compute midpoint: unbounded timespan.") from e
        else:
            raise ValueError("Cannot compute midpoint: unbounded timespan.") from e


def makeEmptyForcedSourceTable(schema):
    """Return a dataframe with the correct columns for diaForcedSources table.

    Returns
    -------
    diaForcedSources : `pandas.DataFrame`
        Empty dataframe.
    """
    diaForcedSources = convertDataFrameToSdmSchema(schema, pd.DataFrame(), tableName="DiaForcedSource")
    return diaForcedSources


def getRegion(exposure):
    """Calculate an enveloping region for an exposure.

    Parameters
    ----------
    exposure : `lsst.afw.image.Exposure`
        Exposure object with calibrated WCS.

    Returns
    -------
    region : `lsst.sphgeom.Region`
        Region enveloping an exposure.
    """
    # Bounding box needs to be a `Box2D` not a `Box2I` for `wcs.pixelToSky()`
    bbox = lsst.geom.Box2D(exposure.getBBox())
    wcs = exposure.getWcs()

    region = lsst.sphgeom.ConvexPolygon([pp.getVector() for pp in wcs.pixelToSky(bbox.getCorners())])

    return region


def paddedRegion(region, margin):
    """Return a region that has been expanded by a buffer.

    Parameters
    ----------
    region : `lsst.sphgeom.Region`
        The region to pad.
    margin : `lsst.sphgeom.Angle`
        The amount by which to increase the region.

    Returns
    -------
    padded : `lsst.sphgeom.Region`
        An enlarged copy of ``region``.
    """
    # region is almost certainly a (padded) detector bounding box.
    if isinstance(region, lsst.sphgeom.ConvexPolygon):
        # This is an ad-hoc, approximate implementation. It should be good
        # enough for catalog loading, but is not a general-purpose solution.
        center = lsst.geom.SpherePoint(region.getCentroid())
        corners = [lsst.geom.SpherePoint(c) for c in region.getVertices()]
        # Approximate the region as a Euclidian square
        # geom.Angle(sphgeom.Angle) converter not pybind-wrapped???
        diagonal_margin = lsst.geom.Angle(margin.asRadians() * math.sqrt(2.0))
        padded = [c.offset(center.bearingTo(c), diagonal_margin) for c in corners]
        return lsst.sphgeom.ConvexPolygon.convexHull([c.getVector() for c in padded])
    elif hasattr(region, "dilatedBy"):
        return region.dilatedBy(margin)
    else:
        return region.getBoundingCircle().dilatedBy(margin)


def getAcceptedTrails(catalog):
    """Return which sources have an accepted trail model fit.

    Parameters
    ----------
    catalog : `lsst.afw.table.SourceCatalog` or `pandas.DataFrame`
        Sources measured by the ``ext_trailedSources_Veres`` plugin.

    Returns
    -------
    accepted : `numpy.ndarray` [`bool`]
        Whether the fit was started and neither failed nor was rejected by
        the plugin's quality cuts.
    """
    attempted = np.asarray(catalog["ext_trailedSources_Veres_algorithmKey"]) == 3
    return attempted & ~np.asarray(catalog["ext_trailedSources_Veres_flag_algorithm"], dtype=bool)


def getFilterExemptTrails(catalog, minLength, maxTemplateRatio, maxNearbyMaskFraction):
    """Return which sources are trails that cuts designed for point sources
    should not remove.

    Run several additional quality checks against the template flux and nearby
    bad mask fractions to avoid exempting artifacts from the reliability cut.

    Parameters
    ----------
    catalog : `lsst.afw.table.SourceCatalog`
        Sources measured by the ``ext_trailedSources_Veres`` plugin, with the
        ``glint_trail`` flag and the forced template flux set.
    minLength : `float` or `None`
        Shortest trail to exempt (pixels), or `None` to exempt no sources.
    maxTemplateRatio : `float`
        Largest PSF flux of the template at the position of an exempt source,
        as a fraction of that of the difference image.
    maxNearbyMaskFraction : `float`
        Largest fraction of the length of an exempt trail that is near bad or
        interpolated pixels.

    Returns
    -------
    exempt : `numpy.ndarray` [`bool`]
        Whether the source has an accepted trail fit at least ``minLength``
        long, is not part of a glint trail, is not on bright template flux,
        and has at most ``maxNearbyMaskFraction`` of its length near bad
        pixels.
    """
    if minLength is None:
        return np.zeros(len(catalog), dtype=bool)
    length = np.asarray(catalog["ext_trailedSources_Veres_length"])
    glint = np.asarray(catalog["glint_trail"], dtype=bool)
    templateFlux = np.asarray(catalog["ip_diffim_forced_template_PsfFlux_instFlux"])
    faintTemplate = templateFlux <= maxTemplateRatio*np.asarray(catalog["slot_PsfFlux_instFlux"])
    awayFromMask = np.asarray(catalog["ext_trailedSources_Veres_nearbyMaskFraction"]) <= maxNearbyMaskFraction
    return getAcceptedTrails(catalog) & (length >= minLength) & ~glint & faintTemplate & awayFromMask
