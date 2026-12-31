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

"""Methods for force photometering direct and difference images at DiaObject
locations.
"""

__all__ = ["DiaForcedSourceTask", "DiaForcedSourcedConfig"]

import numpy as np
import pandas as pd

import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
from lsst.daf.base import DateTime
import lsst.geom as geom
from lsst.meas.base import ApplyApCorrTask, ForcedMeasurementTask
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
from lsst.utils.timer import timeMethod


class DiaForcedSourcedConfig(pexConfig.Config):
    """Configuration for the generic DiaForcedSourcedTask class.
    """
    forcedMeasurement = pexConfig.ConfigurableField(
        target=ForcedMeasurementTask,
        doc="Subtask to force photometer DiaObjects in the direct and "
            "difference images.",
    )
    dropColumns = pexConfig.ListField(
        dtype=str,
        doc="Columns produced in forced measurement that can be dropped upon "
            "creation and storage of the final pandas data.",
    )
    doApCorr = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Apply aperture corrections to the forced PSF fluxes on the "
            "direct and difference images.",
    )
    applyApCorr = pexConfig.ConfigurableField(
        target=ApplyApCorrTask,
        doc="Subtask to apply aperture corrections.",
    )
    historyThreshold = pexConfig.Field(
        dtype=int,
        doc="Minimum number of detections of a diaObject required "
            "to run forced photometry. Set to 1 to include all diaObjects.",
        default=2,
    )
    badFlags = pexConfig.ListField(
        dtype=str,
        doc="Forced sources with any of these flags set in the difference "
            "image measurement are removed. These should match the flags "
            "used to remove diaSources.",
        default=["base_PixelFlags_flag_offimage",
                 "base_PixelFlags_flag_interpolatedCenterAll",
                 "base_PixelFlags_flag_badCenter",
                 "base_PixelFlags_flag_edgeCenter",
                 "base_PixelFlags_flag_nodataCenter",
                 "base_PixelFlags_flag_saturatedCenter",
                 "base_PixelFlags_flag_sat_templateCenter",
                 "base_PixelFlags_flag_spikeCenter",
                 "base_PixelFlags_flag_crCenter",
                 "base_PixelFlags_flag_high_varianceCenterAll",
                 "base_PixelFlags_flag_rejected_templateCenter",
                 ],
    )

    def setDefaults(self):
        self.forcedMeasurement.plugins = ["base_TransformedCentroidFromCoord",
                                          "base_PsfFlux",
                                          "base_PixelFlags"]
        self.forcedMeasurement.doReplaceWithNoise = False
        # attachPsfShapeFootprints reads the record coordinates, so they must
        # be copied into coord_ra/coord_dec.
        self.forcedMeasurement.copyColumns = {
            "id": "diaObjectId",
            "coord_ra": "coord_ra",
            "coord_dec": "coord_dec"}
        self.forcedMeasurement.slots.centroid = "base_TransformedCentroidFromCoord"
        self.forcedMeasurement.slots.psfFlux = "base_PsfFlux"
        self.forcedMeasurement.slots.shape = None
        # Pixels without data are zero in the difference image, and must not be
        # fitted as if they had been measured.
        self.forcedMeasurement.plugins["base_PsfFlux"].badMaskPlanes = ["NO_DATA"]
        pixelFlags = self.forcedMeasurement.plugins["base_PixelFlags"]
        pixelFlags.masksFpAnywhere = ["STREAK", "INJECTED", "INJECTED_TEMPLATE", "HIGH_VARIANCE",
                                      "SAT_TEMPLATE", "SPIKE", "REJECTED_TEMPLATE"]
        pixelFlags.masksFpCenter = ["STREAK", "INJECTED", "INJECTED_TEMPLATE", "HIGH_VARIANCE",
                                    "SAT_TEMPLATE", "SPIKE", "REJECTED_TEMPLATE"]
        self.dropColumns = ['x', 'y', 'parent',
                            'base_TransformedCentroidFromCoord_x',
                            'base_TransformedCentroidFromCoord_y',
                            'base_PsfFlux_instFlux',
                            'base_PsfFlux_instFluxErr', 'base_PsfFlux_area',
                            'slot_PsfFlux_area', 'base_PsfFlux_flag',
                            'slot_PsfFlux_flag',
                            'base_PsfFlux_flag_noGoodPixels',
                            'slot_PsfFlux_flag_noGoodPixels',
                            'base_PsfFlux_flag_edge', 'slot_PsfFlux_flag_edge',
                            'base_PsfFlux_chi2', 'slot_PsfFlux_chi2',
                            'base_PsfFlux_npixels', 'slot_PsfFlux_npixels',
                            ]


class DiaForcedSourceTask(pipeBase.Task):
    """Task for measuring and storing forced sources at DiaObject locations
    in both difference and direct images.
    """
    ConfigClass = DiaForcedSourcedConfig
    _DefaultName = "diaForcedSource"

    def __init__(self, **kwargs):
        pipeBase.Task.__init__(self, **kwargs)
        self.makeSubtask("forcedMeasurement",
                         refSchema=afwTable.SourceTable.makeMinimalSchema())
        if self.config.doApCorr:
            self.makeSubtask("applyApCorr", schema=self.forcedMeasurement.schema)
        missing = [flag for flag in self.config.badFlags if flag not in self.forcedMeasurement.schema]
        if missing:
            raise ValueError(f"badFlags not in the forced measurement schema: {missing}")

    @timeMethod
    def run(self,
            dia_objects,
            updatedDiaObjectIds,
            exposure,
            diffim,
            idGenerator):
        """Measure forced sources on the direct and difference images.

        Parameters
        ----------
        dia_objects : `pandas.DataFrame`
            Catalog of previously observed and newly created DiaObjects
            contained within the difference and direct images. DiaObjects
            must be indexed on the ``diaObjectId`` column.
        updatedDiaObjectIds : `numpy.ndarray` or `None`
            Not used. DiaObjects outside the difference image are dropped, and
            they would have invalid values if they were included.
        exposure : `lsst.afw.image.Exposure`
            Direct image exposure.
        diffim : `lsst.afw.image.Exposure`
            Difference image.
        idGenerator : `lsst.meas.base.IdGenerator`
            Object that generates source IDs and random number generator seeds.

        Returns
        -------
        output_forced_sources : `pandas.DataFrame`
            Catalog of calibrated forced photometered fluxes on both the
            difference and direct images at DiaObject locations. Sources with
            any of ``config.badFlags`` set are removed.
        """
        # Restrict forced source measurement to objects with sufficient history to be reliable.
        objectTable = dia_objects[dia_objects["nDiaSources"] >= self.config.historyThreshold]
        # Pixel flag measurements will crash if any are not on the image.
        objectTable = self._trim_to_exposure(objectTable, diffim)
        if objectTable.empty:
            # The dataframe will be coerced to the correct (empty) format in diaPipe.
            self.metadata["nRemovedBadFlaggedSources"] = 0
            return pd.DataFrame()

        afw_dia_objects = self._convert_from_pandas(objectTable)

        # base_PixelFlags raises if a configured mask plane was never
        # registered. Planes are global, so this covers both images.
        pixelFlags = self.config.forcedMeasurement.plugins["base_PixelFlags"]
        for plane in set(pixelFlags.masksFpAnywhere) | set(pixelFlags.masksFpCenter):
            afwImage.Mask.addMaskPlane(plane)

        idFactoryDiff = idGenerator.make_table_id_factory()

        diffForcedSources = self.forcedMeasurement.generateMeasCat(
            diffim,
            afw_dia_objects,
            diffim.getWcs(),
            idFactory=idFactoryDiff)
        # The pixel flags require a PSF footprint.
        self.forcedMeasurement.attachPsfShapeFootprints(diffForcedSources, diffim)
        self.forcedMeasurement.run(
            diffForcedSources, diffim, afw_dia_objects, diffim.getWcs())
        self._applyApCorr(diffForcedSources, diffim, "difference")

        directForcedSources = self.forcedMeasurement.generateMeasCat(
            exposure,
            afw_dia_objects,
            exposure.getWcs(),
            idFactory=idFactoryDiff)
        self.forcedMeasurement.attachPsfShapeFootprints(directForcedSources, exposure)
        self.forcedMeasurement.run(
            directForcedSources, exposure, afw_dia_objects, exposure.getWcs())
        self._applyApCorr(directForcedSources, exposure, "direct")

        output_forced_sources = self._calibrate_and_merge(diffForcedSources,
                                                          directForcedSources,
                                                          diffim,
                                                          exposure)

        # Drop forced sources on NO_DATA and other bad masked regions.
        output_forced_sources = self._removeBadFlaggedSources(output_forced_sources)
        # Drop superfluous columns from output DataFrame, including pixel
        # flags and aperture correction columns.
        extraColumns = [column for column in output_forced_sources.columns
                        if column.startswith("base_PixelFlags_") or "apCorr" in column]
        output_forced_sources.drop(columns=list(self.config.dropColumns) + extraColumns, inplace=True)
        return output_forced_sources.set_index(
            ["diaObjectId", "diaForcedSourceId"],
            drop=False)

    def _applyApCorr(self, forcedSources, exposure, imageName):
        """Apply the exposure's aperture corrections to the forced fluxes.

        Parameters
        ----------
        forcedSources : `lsst.afw.table.SourceCatalog`
            Forced measurements on ``exposure``. Modified in place.
        exposure : `lsst.afw.image.Exposure`
            Exposure the forced measurements were made on.
        imageName : `str`
            Name of the image for log messages.
        """
        if not self.config.doApCorr:
            return
        apCorrMap = exposure.info.getApCorrMap()
        if apCorrMap is None:
            self.log.warning("The %s image has no aperture correction map; its forced fluxes are "
                             "not aperture corrected.", imageName)
            return
        missing = [name for name in ("base_PsfFlux_instFlux", "base_PsfFlux_instFluxErr")
                   if name not in apCorrMap]
        if missing:
            self.log.warning("The %s image aperture correction map has no %s; its forced fluxes are "
                             "not aperture corrected.", imageName, " or ".join(missing))
            return
        self.applyApCorr.run(catalog=forcedSources, apCorrMap=apCorrMap)

    def _convert_from_pandas(self, input_objects):
        """Create minimal schema SourceCatalog from a pandas DataFrame.

        We need a catalog of this type to run within the forced measurement
        subtask.

        Parameters
        ----------
        input_objects : `pandas.DataFrame`
            DiaObjects with locations and ids. ``

        Returns
        -------
        outputCatalog : `lsst.afw.table.SourceTable`
            Output catalog with minimal schema.
        """
        schema = afwTable.SourceTable.makeMinimalSchema()

        outputCatalog = afwTable.SourceCatalog(schema)
        outputCatalog.reserve(len(input_objects))

        ras = input_objects["ra"].to_numpy()
        decs = input_objects["dec"].to_numpy()
        ids = input_objects.index.to_numpy()
        for obj_id, ra, dec in zip(ids, ras, decs):
            outputRecord = outputCatalog.addNew()
            outputRecord.setId(int(obj_id))
            outputRecord.setCoord(geom.SpherePoint(ra, dec, geom.degrees))
        return outputCatalog

    def _calibrate_and_merge(self,
                             diff_sources,
                             direct_sources,
                             diff_exp,
                             direct_exp):
        """Take the two output catalogs from the ForcedMeasurementTasks and
        calibrate, combine, and convert them to Pandas.

        Parameters
        ----------
        diff_sources : `lsst.afw.table.SourceTable`
            Catalog with PsFluxes measured on the difference image.
        direct_sources : `lsst.afw.table.SourceTable`
            Catalog with PsfFluxes measured on the direct (calexp) image.
        diff_exp : `lsst.afw.image.Exposure`
            Difference exposure ``diff_sources`` were measured on.
        direct_exp : `lsst.afw.image.Exposure`
            Direct (calexp) exposure ``direct_sources`` were measured on.

        Returns
        -------
        output_catalog : `pandas.DataFrame`
            Catalog calibrated diaForcedSources.
        """
        diff_calib = diff_exp.getPhotoCalib()
        direct_calib = direct_exp.getPhotoCalib()

        diff_fluxes = diff_calib.instFluxToNanojansky(diff_sources,
                                                      "slot_PsfFlux")
        direct_fluxes = direct_calib.instFluxToNanojansky(direct_sources,
                                                          "slot_PsfFlux")

        output_catalog = diff_sources.asAstropy().to_pandas()
        output_catalog.rename(columns={"coord_ra": "ra", "coord_dec": "dec"}, inplace=True)
        # afwTable source catalogs store coordinates as radians, but the
        # output must be in degrees
        output_catalog.loc[:, "ra"] = np.rad2deg(output_catalog.loc[:, "ra"])
        output_catalog.loc[:, "dec"] = np.rad2deg(output_catalog.loc[:, "dec"])
        output_catalog.rename(columns={"id": "diaForcedSourceId",
                                       "slot_PsfFlux_instFlux": "psfFlux",
                                       "slot_PsfFlux_instFluxErr": "psfFluxErr",
                                       "slot_Centroid_x": "x",
                                       "slot_Centroid_y": "y"},
                              inplace=True)
        output_catalog.loc[:, "psfFlux"] = diff_fluxes[:, 0]
        output_catalog.loc[:, "psfFluxErr"] = diff_fluxes[:, 1]

        output_catalog["scienceFlux"] = direct_fluxes[:, 0]
        output_catalog["scienceFluxErr"] = direct_fluxes[:, 1]

        midpointMjdTai = direct_exp.visitInfo.date.get(system=DateTime.MJD)
        output_catalog["visit"] = direct_exp.visitInfo.id
        output_catalog["detector"] = direct_exp.detector.getId()
        output_catalog["midpointMjdTai"] = midpointMjdTai
        output_catalog["band"] = diff_exp.getFilter().bandLabel
        # Pandas requires a naive UTC datetime.
        output_catalog["timeProcessedMjdTai"] = DateTime.now().get(system=DateTime.MJD, scale=DateTime.TAI)
        # TODO: propagate actual flags (DM-42355)

        return output_catalog

    def _trim_to_exposure(self, diaObjects, exposure):
        """Remove DiaObjects whose positions are outside an exposure.

        Parameters
        ----------
        diaObjects : `pandas.DataFrame`
            DiaObjects with ``ra`` and ``dec`` columns in degrees.
        exposure : `lsst.afw.image.Exposure`
            Exposure to check against.

        Returns
        -------
        output : `pandas.DataFrame`
            The DiaObjects whose positions fall on a pixel of ``exposure``.
        """
        bbox = geom.Box2D(exposure.getBBox())
        x, y = exposure.getWcs().skyToPixelArray(diaObjects["ra"].to_numpy(),
                                                 diaObjects["dec"].to_numpy(),
                                                 degrees=True)
        return diaObjects[bbox.contains(x, y)]

    def _removeBadFlaggedSources(self, forcedSources):
        """Remove forced sources with any of ``config.badFlags`` set.

        Parameters
        ----------
        forcedSources : `pandas.DataFrame`
            Forced sources with the difference image measurement flags.

        Returns
        -------
        output : `pandas.DataFrame`
            The forced sources with none of ``config.badFlags`` set.
        """
        bad = np.zeros(len(forcedSources), dtype=bool)
        for flag in self.config.badFlags:
            flagged = forcedSources[flag].to_numpy(dtype=bool)
            nFlagged = np.count_nonzero(flagged)
            if nFlagged > 0:
                self.log.debug("Found %d forced sources with flag %s.", nFlagged, flag)
            bad |= flagged
        nBad = np.count_nonzero(bad)
        self.metadata["nRemovedBadFlaggedSources"] = nBad
        self.log.info("Removed %d of %d forced sources with bad flags.", nBad, len(forcedSources))
        return forcedSources[~bad]
