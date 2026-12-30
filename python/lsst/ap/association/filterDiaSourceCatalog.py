# This file is part of ap_association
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

__all__ = (
    "FilterDiaSourceCatalogConfig",
    "FilterDiaSourceCatalogTask",
    "FilterDiaSourceReliabilityConfig",
    "FilterDiaSourceReliabilityTask"
)

import numpy as np

import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as connTypes
from lsst.utils.timer import timeMethod

from .utils import getAcceptedTrails, getFilterExemptTrails


class FilterDiaSourceCatalogConnections(
    pipeBase.PipelineTaskConnections,
    dimensions=("instrument", "visit", "detector"),
    defaultTemplates={"coaddName": "deep", "fakesType": ""},
):
    """Connections class for FilterDiaSourceCatalogTask."""

    diaSourceCat = connTypes.Input(
        doc="Catalog of DiaSources produced during image differencing.",
        name="{fakesType}{coaddName}Diff_diaSrc",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )

    diffImVisitInfo = connTypes.Input(
        doc="VisitInfo of diffIm.",
        name="{fakesType}{coaddName}Diff_differenceExp.visitInfo",
        storageClass="VisitInfo",
        dimensions=("instrument", "visit", "detector"),
    )

    filteredDiaSourceCat = connTypes.Output(
        doc="Output catalog of DiaSources after filtering.",
        name="{fakesType}{coaddName}Diff_candidateDiaSrc",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )

    rejectedDiaSources = connTypes.Output(
        doc="Optional output storing all the rejected DiaSources.",
        name="{fakesType}{coaddName}Diff_rejectedDiaSrc",
        storageClass="SourceCatalog",
        dimensions={"instrument", "visit", "detector"},
    )

    longTrailedSources = connTypes.Output(
        doc="Optional output temporarily storing the diaSources removed by the trail filter.",
        dimensions=("instrument", "visit", "detector"),
        storageClass="ArrowAstropy",
        name="{fakesType}{coaddName}Diff_longTrailedSrc",
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)
        if not self.config.doWriteRejectedSkySources:
            self.outputs.remove("rejectedDiaSources")
        if not self.config.doTrailedSourceFilter:
            self.outputs.remove("longTrailedSources")
        if not self.config.doWriteTrailedSources:
            self.outputs.remove("longTrailedSources")


class FilterDiaSourceCatalogConfig(
    pipeBase.PipelineTaskConfig, pipelineConnections=FilterDiaSourceCatalogConnections
):
    """Config class for FilterDiaSourceCatalogTask."""

    doRemoveSkySources = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Input DiaSource catalog contains SkySources that should be "
        "removed before storing the output DiaSource catalog.",
    )

    doWriteRejectedSkySources = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Store the output DiaSource catalog containing all the rejected "
        "sky sources."
    )

    badFlagList = pexConfig.ListField(
        dtype=str,
        default=[
            "slot_Centroid_flag",
            "base_PixelFlags_flag_crCenter",
            "base_PixelFlags_flag_high_varianceCenterAll",
            "base_PixelFlags_flag_rejected_templateCenter",
        ],
        doc="List of flags which cause a source to be removed.",
    )

    doRemoveNegativeDirectImageSources = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Remove DIASources with negative scienceFlux/scienceFluxErr "
        "according to a configurable threshold.",
    )

    minAllowedDirectSnr = pexConfig.Field(
        dtype=float,
        doc="Minimum allowed ratio of scienceFlux/scienceFluxErr.",
        default=-2.0,
    )

    doTrailedSourceFilter = pexConfig.Field(
        doc="Run trailedSourceFilter to remove long trailed sources from the"
            "diaSource output catalog.",
        dtype=bool,
        default=True,
    )

    doWriteTrailedSources = pexConfig.Field(
        doc="Write trailed diaSources sources to a table.",
        dtype=bool,
        default=True,
        deprecated="Trailed sources will not be written out during production."
    )

    max_trail_length = pexConfig.Field(
        dtype=float,
        doc="Length of long trailed sources to remove from the input catalog, "
            "in arcseconds per second. Default comes from DMTN-199, which "
            "requires removal of sources with trails longer than 10 "
            "degrees/day, which is 36000/3600/24 arcsec/second, or roughly"
            "0.416 arcseconds per second.",
        default=36000/3600.0/24.0,
    )
    estimatedPixelScale = pexConfig.Field(
        dtype=float,
        doc="Approximate plate scale, in arcseconds/pixel."
            "Used to convert trail length if the catalog calculation fails.",
        default=0.2,
    )


class FilterDiaSourceCatalogTask(pipeBase.PipelineTask):
    """Filter sources from a DiaSource catalog based on their trail length,
    sky sources, and bad flags.
    """

    ConfigClass = FilterDiaSourceCatalogConfig
    _DefaultName = "filterDiaSourceCatalog"

    @timeMethod
    def run(self, diaSourceCat, diffImVisitInfo):
        """Filter sources from the supplied DiaSource catalog.

        DiaSources are filtered based on criteria including trail length,
        whether they are a sky source, and whether they have one or more bad
        flags. Any source which meets a filtering criteria is removed from the
        main output catalog and optionally saved in one or more separate output
        catalogs.

        Parameters
        ----------
        diaSourceCat : `lsst.afw.table.SourceCatalog`
            Catalog of sources measured on the difference image.
        diffImVisitInfo:  `lsst.afw.image.VisitInfo`
            VisitInfo for the difference image corresponding to diaSourceCat.

        Returns
        -------
        filterResults : `lsst.pipe.base.Struct`

            ``filteredDiaSourceCat`` : `lsst.afw.table.SourceCatalog`
                The catalog of filtered sources.
            ``rejectedDiaSources`` : `lsst.afw.table.SourceCatalog`
                The catalog of rejected sources.
            ``longTrailedSources`` : `astropy.table.Table`
                DiaSources removed by the trail filter: accepted trails at
                least max_trail_length*exposure_time long, or that touch the
                image edge. Only present if ``config.doWriteTrailedSources`` is
                set.
        """
        exposure_time = diffImVisitInfo.exposureTime
        rejected_mask = np.zeros(len(diaSourceCat), dtype=bool)
        if self.config.doRemoveSkySources:
            sky_source_column = diaSourceCat["sky_source"]
            self.log.info(f"Filtered {np.sum(sky_source_column & ~rejected_mask)} sky sources.")
            rejected_mask |= sky_source_column

        for flag in self.config.badFlagList:
            flag_mask = diaSourceCat[flag]
            if flag == "slot_Centroid_flag":
                # The trail centroid replaces the flagged one when the catalog
                # is standardized.
                accepted = getAcceptedTrails(diaSourceCat)
                self.log.info("Ignoring %s for %d trailed sources.", flag, np.sum(flag_mask & accepted))
                flag_mask = flag_mask & ~accepted
            self.log.info(f"Filtered {np.sum(flag_mask & ~rejected_mask)} sources with flag {flag}.")
            rejected_mask |= flag_mask

        if self.config.doRemoveNegativeDirectImageSources:
            direct_snr = (diaSourceCat["ip_diffim_forced_PsfFlux_instFlux"]
                          / diaSourceCat["ip_diffim_forced_PsfFlux_instFluxErr"])
            too_negative = direct_snr < self.config.minAllowedDirectSnr
            self.log.info(f"Filtered {np.sum(too_negative & ~rejected_mask)} negative direct sources.")
            rejected_mask |= too_negative

        # DiaSources removed by the trail filter are persisted separately from
        # diaSources that were removed for other reasons.
        filterResults = pipeBase.Struct(rejectedDiaSources=diaSourceCat[rejected_mask].copy(deep=True))
        num_long_trails = 0
        if self.config.doTrailedSourceFilter:
            length_mask = self._check_dia_source_trail(diaSourceCat, exposure_time)
            bbox_mask = self._check_dia_source_trail_bbox(diaSourceCat, exposure_time)
            edge_mask = (getAcceptedTrails(diaSourceCat)
                         & diaSourceCat["ext_trailedSources_Veres_flag_edge"])
            num_length_filtered = np.sum(length_mask & ~rejected_mask)
            num_bbox_filtered = np.sum(bbox_mask & ~rejected_mask)
            num_long_trails = int(num_length_filtered + num_bbox_filtered)
            trail_mask = length_mask | bbox_mask | edge_mask
            self.log.info("Filtered %d sources with a trail longer than %.1f arcseconds.",
                          num_long_trails, self.config.max_trail_length*exposure_time)
            if self.config.doWriteTrailedSources:
                filterResults.longTrailedSources = diaSourceCat[trail_mask].copy(deep=True).asAstropy()
            rejected_mask |= trail_mask

        num_input = len(diaSourceCat)
        diaSourceCat = diaSourceCat[~rejected_mask].copy(deep=True)
        filterResults.filteredDiaSourceCat = diaSourceCat
        num_filtered = num_input - len(diaSourceCat)
        self.log.info("Filtered %d of %d input DiaSources; %d DiaSources remain for association.",
                      num_filtered, num_input, len(diaSourceCat))
        self.metadata.add("num_filtered", num_filtered)
        self.metadata.add("num_long_trails", num_long_trails)
        return filterResults

    def _check_dia_source_trail(self, dia_sources, exposure_time):
        """Find DiaSources with long trails.

        Parameters
        ----------
        dia_sources : `lsst.afw.table.SourceCatalog`
            Input diaSources to check for trail lengths.
        exposure_time : `float`
            Exposure time from difference image.

        Returns
        -------
        trail_mask : `numpy.ndarray` [`bool`]
            Mask of diaSources whose accepted trail is at least
            ``config.max_trail_length`` times the exposure time long.
        """
        pixelScale = self._estimate_pixel_scale(dia_sources)
        accepted = getAcceptedTrails(dia_sources)
        length = dia_sources["ext_trailedSources_Veres_length"]
        return accepted & (length >= self.config.max_trail_length*exposure_time/pixelScale)

    def _check_dia_source_trail_bbox(self, dia_sources, exposure_time):
        """Check the bounding boxes of DiaSources without an accepted trail.

        A long trail that the trail fit missed is caught by comparing its
        footprint bounding box to the max trail length threshold.

        Parameters
        ----------
        dia_sources : `lsst.afw.table.SourceCatalog`
            Input diaSources to check.
        exposure_time : `float`
            Exposure time from difference image.

        Returns
        -------
        bbox_mask : `numpy.ndarray`
            Boolean mask for diaSources whose footprint bounding box width,
            height, or diagonal exceeds the max trail length threshold.
        """
        pixelScale = self._estimate_pixel_scale(dia_sources)
        max_length_pixels = self.config.max_trail_length * exposure_time / pixelScale

        accepted = getAcceptedTrails(dia_sources)
        bbox_mask = np.zeros(len(dia_sources), dtype=bool)

        for i in np.where(~accepted)[0]:
            bbox = dia_sources[i].getFootprint().getBBox()
            width = bbox.getWidth()
            height = bbox.getHeight()
            diagonal = np.sqrt(width ** 2 + height ** 2)
            if diagonal >= max_length_pixels:
                bbox_mask[i] = True

        return bbox_mask

    def _estimate_pixel_scale(self, catalog):
        """Quickly calculate the pixel scale from catalog values

        Will return a fallback value from the task config if there is any error

        Parameters
        ----------
        catalog : `lsst.afw.table.SourceCatalog`
            Catalog of sources measured on the difference image.

        Returns
        -------
        scale : `float`
            Pixel scale of the catalog, in arcseconds/pixel
        """
        nSrc = len(catalog)
        if nSrc < 2:
            return self.config.estimatedPixelScale
        try:
            coordKey = catalog.getCoordKey()
            decVals = catalog[coordKey.getDec()]  # in radians
            raVals = catalog[coordKey.getRa()]  # in radians
            xVals = catalog.getX()
            yVals = catalog.getY()
            # Find two points that are well separated for the calculation
            # Start with a point near one edge, and find the furthest point
            #  from there
            iMin = np.argmin(xVals)
            dist = np.sqrt((xVals[iMin] - xVals)**2 + (yVals[iMin] - yVals)**2)
            iMax = np.argmax(dist)
            # Use the spherical law of cosines:
            t1 = np.sin(decVals[iMin])*np.sin(decVals[iMax])
            t2 = np.cos(decVals[iMin])*np.cos(decVals[iMax])*np.cos(raVals[iMin] - raVals[iMax])
            separation = np.arccos(t1 + t2)  # in radians
            scale = separation/max(dist)*3600*180/np.pi  # convert to arcseconds/pixel
        except Exception as e:
            self.log.warning("Error encountered estimating the pixel scale from the catalog: %s", e)
            return self.config.estimatedPixelScale
        else:
            if abs(scale - self.config.estimatedPixelScale)/self.config.estimatedPixelScale > 0.1:
                self.log.warning(f"Calculated pixel scale of {scale} too different from estimated value "
                                 f"{self.config.estimatedPixelScale}. Falling back on estimate.")
                return self.config.estimatedPixelScale
            else:
                return scale


class FilterDiaSourceReliabilityConnections(
    pipeBase.PipelineTaskConnections,
    dimensions=("instrument", "visit", "detector"),
    defaultTemplates={"coaddName": "deep", "fakesType": ""}
):
    diaSourceCat = connTypes.Input(
        doc="Catalog of DiaSources produced during image differencing.",
        name="{fakesType}{coaddName}Diff_candidateDiaSrc",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )
    reliability = connTypes.Input(
        doc="Reliability (e.g. real/bogus) classificiation of diaSourceCat sources.",
        name="{fakesType}{coaddName}RealBogusSources",
        storageClass="Catalog",
        dimensions=("instrument", "visit", "detector"),
    )
    filteredDiaSources = connTypes.Output(
        doc="Accepted diaSource catalog filtered by reliability score.",
        name="dia_source_high_reliability",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )
    rejectedDiaSources = connTypes.Output(
        doc="Rejected diaSource catalog with low reliability scores.",
        name="dia_source_low_reliability",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )


class FilterDiaSourceReliabilityConfig(
    pipeBase.PipelineTaskConfig, pipelineConnections=FilterDiaSourceReliabilityConnections
):
    """Configuration for the FilterDiaSourceReliabilityTask."""
    minReliability = pexConfig.Field(
        doc="Minimum reliability score to keep a source in the DiaSource catalog.",
        dtype=float,
        default=0.0,
    )
    minExemptTrailLength = pexConfig.Field(
        dtype=float,
        doc="Keep sources with any reliability score if they have an accepted "
            "trail fit at least this long (pixels) and are not in a glint "
            "trail. The reliability model gives low scores to long trails. Set "
            "to None to filter them by score.",
        default=10.0,
        optional=True,
    )
    maxExemptTemplateRatio = pexConfig.Field(
        dtype=float,
        doc="Apply `minExemptTrailLength` only to sources where the PSF flux of "
            "the template is at most this fraction of the PSF flux of the "
            "difference image. Long sources on brighter template flux are "
            "mostly residuals of bad subtractions.",
        default=0.25,
    )
    maxExemptNearbyMaskFraction = pexConfig.RangeField(
        dtype=float,
        doc="Apply `minExemptTrailLength` only to sources where at most this "
            "fraction of the trail length is near bad masked pixels. "
            "Artifacts around bad pixels can look like trails.",
        default=0.2,
        min=0.0,
        max=1.0,
        inclusiveMax=True,
    )


class FilterDiaSourceReliabilityTask(pipeBase.PipelineTask):
    """Filter DiaSource catalog by reliability score.

    Parameters
    ----------
    diaSourceSchema: `lsst.afw.table.Schema`
        Schema for the input DiaSource catalog.
    diaSourceCat : `lsst.afw.table.SourceCatalog`
        Catalog of DiaSources produced during image differencing.
    reliability : `lsst.afw.table.SourceCatalog`, optional
        Reliability (e.g. real/bogus) classification of the sources in `diaSourceCat`.

    Returns
    -------
    filteredResults : `lsst.pipe.base.Struct`

        ``filteredDiaSources`` : `lsst.afw.table.SourceCatalog`
            Catalog of unstandardized DiaSources filtered by reliability score.
        ``rejectedDiaSources`` : `lsst.afw.table.SourceCatalog`
            Catalog of unstandardized DiaSources that were rejected due to low
            reliability scores.
    """

    ConfigClass = FilterDiaSourceReliabilityConfig
    _DefaultName = "filterDiaSourceReliability"

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        outputs = self.run(**inputs)
        butlerQC.put(outputs, outputRefs)

    def run(self, diaSourceCat, reliability):
        """Run the task to filter DiaSources by reliability."""

        # Copy the scores in the output catalog
        if np.all(diaSourceCat['id'] == reliability['id']):
            diaSourceCat['reliability'] = reliability['score']
            src_key = reliability.schema.find('version').key
            dst_key = diaSourceCat.schema.find('reliabilityVersion').key
            for i in range(len(diaSourceCat)):
                diaSourceCat[i].set(dst_key, reliability[i].get(src_key))
        else:
            # If the identifiers do not match, we cannot filter reliably.
            raise ValueError(
                "Reliability ids do not match DiaSource ids.")

        # Filter the DiaSource catalog by reliability score
        low_reliability = diaSourceCat["reliability"] < self.config.minReliability
        exempt = getFilterExemptTrails(diaSourceCat, self.config.minExemptTrailLength,
                                       self.config.maxExemptTemplateRatio,
                                       self.config.maxExemptNearbyMaskFraction)
        self.log.info("Keeping %d trailed sources with low reliability.", np.sum(low_reliability & exempt))
        low_reliability &= ~exempt
        rejectedDiaSources = diaSourceCat[low_reliability].copy(deep=True)
        filteredDiaSources = diaSourceCat[~low_reliability].copy(deep=True)

        self.log.info(f"Filtered {np.sum(low_reliability)} sources with low reliability.")

        return pipeBase.Struct(
            filteredDiaSources=filteredDiaSources,
            rejectedDiaSources=rejectedDiaSources
        )
