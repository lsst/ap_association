#
# LSST Data Management System
# Copyright 2008-2016 AURA/LSST.
#
# This product includes software developed by the
# LSST Project (http://www.lsst.org/).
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
# You should have received a copy of the LSST License Statement and
# the GNU General Public License along with this program.  If not,
# see <https://www.lsstcorp.org/LegalNotices/>.
#

"""PipelineTask for associating DiaSources with previous DiaObjects.

Additionally performs forced photometry on the calibrated and difference
images at the updated locations of DiaObjects.
"""

__all__ = ("DiaPipelineConfig",
           "DiaPipelineTask",
           "DiaPipelineConnections")


import dataclasses

import lsst.dax.apdb as daxApdb
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as connTypes
import lsst.sphgeom

from astropy.table import Table
import numpy as np
import pandas as pd
from lsst.ap.association import (
    AssociationTask,
    DiaForcedSourceTask,
    PackageAlertsTask)

from lsst.ap.association.loadDiaCatalogs import loadDiaObjectsFromApdb, loadDiaSourcesFromApdb, \
    loadDiaForcedSourcesFromApdb
from lsst.ap.association.utils import makeEmptyForcedSourceTable, getRegion, paddedRegion, \
    readMpcOrbitsSchema, readSchemaFromApdb
from lsst.daf.base import DateTime
from lsst.meas.base import DetectorVisitIdGeneratorConfig, \
    DiaObjectCalculationTask
from lsst.pipe.tasks.schemaUtils import convertDataFrameToSdmSchema, checkSdmSchemaColumns, \
    dropEmptyColumns, make_empty_catalog
from lsst.pipe.tasks.ssoAssociation import SolarSystemAssociationTask
from lsst.utils.timer import timeMethod, duration_from_timeMethod


class TooManyDiaObjectsError(pipeBase.AlgorithmError):
    """Raised if there are an unusually large number of unassociated DiaSources.
    This is usually indicative of an image subtraction error, and needs to be
    caught before updating the APDB with a large number of spurious entries.
    """
    def __init__(self, *, nNewDiaObjects, threshold):
        msg = ("Aborting processing before writing to the APDB."
               f" {nNewDiaObjects} new DiaObjects would be created, which exceeds the"
               f" configured maximum of {threshold}")
        super().__init__(msg)
        self.nNewDiaObjects = nNewDiaObjects
        self.threshold = threshold

    @property
    def metadata(self):
        return {"nNewDiaObjects": self.nNewDiaObjects,
                "threshold": self.threshold
                }


class PostApdbUpdateError(pipeBase.AlgorithmError):
    """Raised for any error that occurs after the APDB has been updated.
    This allows partial outputs to be written, and signals that processing
    can't be retried.
    """
    def __init__(self, *, errorMsg):
        msg = ("Aborting processing after writing to the APDB. "
               "This image cannot be retried! "
               "The original error was:\n"
               f"{errorMsg}")
        super().__init__(msg)

    @property
    def metadata(self):
        return {}


class DiaPipelineConnections(
        pipeBase.PipelineTaskConnections,
        dimensions=("instrument", "visit", "detector"),
        defaultTemplates={"coaddName": "deep", "fakesType": ""}):
    """Butler connections for DiaPipelineTask.
    """
    diaSourceTable = connTypes.Input(
        doc="Catalog of calibrated DiaSources.",
        name="{fakesType}{coaddName}Diff_diaSrcTable",
        storageClass="DataFrame",
        dimensions=("instrument", "visit", "detector"),
    )
    solarSystemObjectTable = connTypes.Input(
        doc="Catalog of SolarSolarSystem objects expected to be observable in "
            "this detectorVisit.",
        name="preloaded_SsObjects",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "group", "detector"),
        minimum=0,
    )
    diffIm = connTypes.Input(
        doc="Difference image on which the DiaSources were detected.",
        name="{fakesType}{coaddName}Diff_differenceExp",
        storageClass="ExposureF",
        dimensions=("instrument", "visit", "detector"),
    )
    exposure = connTypes.Input(
        doc="Calibrated exposure differenced with a template image during "
            "image differencing.",
        name="{fakesType}calexp",
        storageClass="ExposureF",
        dimensions=("instrument", "visit", "detector"),
    )
    template = connTypes.Input(
        doc="Warped template used to create `subtractedExposure`. Not PSF "
            "matched.",
        dimensions=("instrument", "visit", "detector"),
        storageClass="ExposureF",
        name="{fakesType}{coaddName}Diff_templateExp",
    )
    preloadedDiaObjects = connTypes.Input(
        doc="DiaObjects preloaded from the APDB.",
        name="preloaded_diaObjects",
        storageClass="DataFrame",
        dimensions=("instrument", "group", "detector"),
    )
    preloadedDiaSources = connTypes.Input(
        doc="DiaSources preloaded from the APDB.",
        name="preloaded_diaSources",
        storageClass="DataFrame",
        dimensions=("instrument", "group", "detector"),
    )
    preloadedDiaForcedSources = connTypes.Input(
        doc="DiaForcedSources preloaded from the APDB.",
        name="preloaded_diaForcedSources",
        storageClass="DataFrame",
        dimensions=("instrument", "group", "detector"),
    )
    apdbMarker = connTypes.Output(
        doc="Marker dataset storing the configuration of the Apdb for each "
            "visit/detector. Used to signal the completion of the pipeline.",
        name="apdb_marker",
        storageClass="Config",
        dimensions=("instrument", "visit", "detector"),
    )
    associatedDiaSources = connTypes.Output(
        doc="Optional output storing the DiaSource catalog after matching, "
            "calibration, and standardization for insertion into the Apdb.",
        name="{fakesType}{coaddName}Diff_assocDiaSrc",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )
    associatedSsSources = connTypes.Output(
        doc="Optional output storing ssSource data computed during association.",
        name="{fakesType}{coaddName}Diff_associatedSsSources",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )
    unassociatedSsObjects = connTypes.Output(
        doc="Expected locations of an ssObject with no source",
        name="ssUnassociatedObjects",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )

    diaForcedSources = connTypes.Output(
        doc="Optional output storing the forced sources computed at the diaObject positions.",
        name="{fakesType}{coaddName}Diff_diaForcedSrc",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )
    diaObjects = connTypes.Output(
        doc="Optional output storing the updated diaObjects associated to these sources.",
        name="{fakesType}{coaddName}Diff_diaObject",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )
    newDiaSources = connTypes.Output(
        doc="New diaSources not associated with an existing diaObject that"
        " were used to create a new diaObject",
        name="{fakesType}new_dia_source",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )
    marginalDiaSources = connTypes.Output(
        doc="Low SNR diaSources not associated with an existing diaObject that"
        " were rejected instead of creating a new diaObject",
        name="{fakesType}marginal_new_dia_source",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)

        if config.input_image_type == "future":
            self.diffIm = dataclasses.replace(self.diffIm, storageClass="DifferenceImage")
            self.exposure = dataclasses.replace(self.exposure, storageClass="VisitImage")
            self.template = dataclasses.replace(self.template, storageClass="DifferenceImage")

        if not config.doWriteAssociatedSources:
            self.outputs.remove("associatedDiaSources")
            self.outputs.remove("diaForcedSources")
            self.outputs.remove("diaObjects")
            self.outputs.remove("newDiaSources")
            self.outputs.remove("marginalDiaSources")
        else:
            if not config.doRunForcedMeasurement:
                self.outputs.remove("diaForcedSources")
            if not config.filterUnAssociatedSources:
                self.outputs.remove("newDiaSources")
                self.outputs.remove("marginalDiaSources")
        if not config.doSolarSystemAssociation:
            self.inputs.remove("solarSystemObjectTable")
        if (not config.doWriteAssociatedSources) or (not config.doSolarSystemAssociation):
            self.outputs.remove("associatedSsSources")
            self.outputs.remove("unassociatedSsObjects")
        if config.doReloadAllApdbCatalogs:
            # If this is set, the complete history will be read from the APDB
            # during association and the preloaded catalogs will not be used.
            self.inputs.remove("preloadedDiaObjects")
            self.inputs.remove("preloadedDiaForcedSources")
        if config.doReloadDiaSources or config.doReloadAllApdbCatalogs:
            self.inputs.remove("preloadedDiaSources")

    def adjustQuantum(self, inputs, outputs, label, dataId):
        """Override to make adjustments to `lsst.daf.butler.DatasetRef` objects
        in the `lsst.daf.butler.core.Quantum` during the graph generation stage
        of the activator.

        This implementation checks to make sure that the filters in the dataset
        are compatible with AP processing as set by the Apdb/DPDD schema.

        Parameters
        ----------
        inputs : `dict`
            Dictionary whose keys are an input (regular or prerequisite)
            connection name and whose values are a tuple of the connection
            instance and a collection of associated `DatasetRef` objects.
            The exact type of the nested collections is unspecified; it can be
            assumed to be multi-pass iterable and support `len` and ``in``, but
            it should not be mutated in place.  In contrast, the outer
            dictionaries are guaranteed to be temporary copies that are true
            `dict` instances, and hence may be modified and even returned; this
            is especially useful for delegating to `super` (see notes below).
        outputs : `dict`
            Dict of output datasets, with the same structure as ``inputs``.
        label : `str`
            Label for this task in the pipeline (should be used in all
            diagnostic messages).
        data_id : `lsst.daf.butler.DataCoordinate`
            Data ID for this quantum in the pipeline (should be used in all
            diagnostic messages).

        Returns
        -------
        adjusted_inputs : `dict`
            Dict of the same form as ``inputs`` with updated containers of
            input `DatasetRef` objects.  Connections that are not changed
            should not be returned at all.  Datasets may only be removed, not
            added.  Nested collections may be of any multi-pass iterable type,
            and the order of iteration will set the order of iteration within
            `PipelineTask.runQuantum`.
        adjusted_outputs : `dict`
            Dict of updated output datasets, with the same structure and
            interpretation as ``adjusted_inputs``.

        Raises
        ------
        ScalarError
            Raised if any `Input` or `PrerequisiteInput` connection has
            ``multiple`` set to `False`, but multiple datasets.
        NoWorkFound
            Raised to indicate that this quantum should not be run; not enough
            datasets were found for a regular `Input` connection, and the
            quantum should be pruned or skipped.
        FileNotFoundError
            Raised to cause QuantumGraph generation to fail (with the message
            included in this exception); not enough datasets were found for a
            `PrerequisiteInput` connection.
        """
        _, refs = inputs["diffIm"]
        for ref in refs:
            if ref.dataId["band"] not in self.config.validBands:
                raise ValueError(
                    f"Requested '{ref.dataId['band']}' not in "
                    "DiaPipelineConfig.validBands. To process bands not in "
                    "the standard Rubin set (ugrizy) you must add the band to "
                    "the validBands list in DiaPipelineConfig and add the "
                    "appropriate columns to the Apdb schema.")
        return super().adjustQuantum(inputs, outputs, label, dataId)


class DiaPipelineConfig(pipeBase.PipelineTaskConfig,
                        pipelineConnections=DiaPipelineConnections):
    """Config for DiaPipelineTask.
    """
    input_image_type = pexConfig.ChoiceField[str](
        doc="Type of the input images. run() takes lsst.afw.image.ExposureF"
            " either way.",
        allowed={
            "legacy": "Read `lsst.afw.image.ExposureF`.",
            "future": "Read `lsst.images.VisitImage` for the science image and"
                      " `lsst.images.DifferenceImage` for the difference image and"
                      " template.",
        },
        optional=False,
        default="legacy",
    )
    coaddName = pexConfig.Field(
        doc="coadd name: typically one of deep, goodSeeing, or dcr",
        dtype=str,
        default="deep",
    )
    apdb_config_url = pexConfig.Field(
        dtype=str,
        default=None,
        optional=False,
        doc="A config file specifying the APDB and its connection parameters, "
            "typically written by the apdb-cli command-line utility. "
            "The database must already be initialized.",
    )
    validBands = pexConfig.ListField(
        dtype=str,
        default=["u", "g", "r", "i", "z", "y"],
        doc="List of bands that are valid for AP processing. To process a "
            "band not on this list, the appropriate band specific columns "
            "must be added to the Apdb schema in dax_apdb.",
    )
    associator = pexConfig.ConfigurableField(
        target=AssociationTask,
        doc="Task used to associate DiaSources with DiaObjects.",
    )
    doSolarSystemAssociation = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Process SolarSystem objects through the pipeline.",
    )
    solarSystemAssociator = pexConfig.ConfigurableField(
        target=SolarSystemAssociationTask,
        doc="Task used to associate DiaSources with SolarSystemObjects.",
    )
    diaCalculation = pexConfig.ConfigurableField(
        target=DiaObjectCalculationTask,
        doc="Task to compute summary statistics for DiaObjects.",
    )
    doReloadDiaObjects = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Drop preloaded DiaObjects and reload them from the APDB?"
            "Used in production when the very latest objects from the APDB "
            "are needed. Ignored and superseded if `doReloadAllApdbCatalogs` "
            "is set.",
    )
    doReloadDiaSources = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Read the DiaSource history from the APDB during association, "
            "instead of using the catalog from preload? If unset, "
            "`LoadDiaCatalogsConfig.doLoadDiaSources` must be set. Ignored and "
            "superseded if `doReloadAllApdbCatalogs` is set.",
    )
    doReloadAllApdbCatalogs = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Read the complete DiaObject, DiaSource, and DiaForcedSource "
            "history from the APDB during association? Use only during "
            "reprocessing, and never in Prompt Processing.",
    )
    angleMargin = pexConfig.RangeField(
        doc="Padding to add when reloading catalogs from the APDB. "
            "Smaller than the padding used for ``LoadDiaCatalogsTask`` because "
            "this task is after astrometric calibration.",
        dtype=float,
        default=2,
        min=0,
    )
    doRunForcedMeasurement = pexConfig.Field(
        dtype=bool,
        default=True,
        deprecated="Added to allow disabling forced sources for performance "
                   "reasons during the ops rehearsal. "
                   "It is expected to be removed.",
        doc="Run forced measurement on all of the diaObjects? "
            "This should only be turned off for debugging purposes.",
    )
    diaForcedSource = pexConfig.ConfigurableField(
        target=DiaForcedSourceTask,
        doc="Task used for force photometer DiaObject locations in direct and "
            "difference images.",
    )
    forcedReliabilityThreshold = pexConfig.Field(
        dtype=float,
        default=0.5,
        doc="Minimum reliability score of constituent diaSources to use when "
            "determining whether to calculate forced photometry for a "
            "diaObject.",
    )
    forcedTrailLengthThreshold = pexConfig.Field(
        dtype=float,
        default=1.4,
        doc="Maximum trail length (arseconds) of constituent diaSources to use "
            "when determining whether to calculate forced photometry for a "
            "diaObject.",
    )
    forcedBadFlags = pexConfig.ListField(
        dtype=str,
        default=["glint_trail", "isDipole"],
        doc="Flags of constituent diaSources to exclude when determining "
            "whether to calculate forced photometry for a diaObject.",
    )
    alertPackager = pexConfig.ConfigurableField(
        target=PackageAlertsTask,
        doc="Subtask for packaging Ap data into alerts.",
    )
    doPackageAlerts = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Package Dia-data into serialized alerts for distribution and "
            "write them to disk.",
    )
    doWriteAssociatedSources = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Write out associated DiaSources, DiaForcedSources, and DiaObjects, "
            "formatted following the Science Data Model.",
    )
    imagePixelMargin = pexConfig.RangeField(
        dtype=int,
        default=10,
        min=0,
        doc="Pad the image by this many pixels before removing off-image "
            "diaObjects for association.",
    )
    filterUnAssociatedSources = pexConfig.Field(
        dtype=bool,
        default=True,
        doc="Check unassociated diaSources for quality before creating new ."
        "diaObjects. DiaSources that are associated with existing diaObjects "
        "will not be affected."
    )
    newObjectBadFlags = pexConfig.ListField(
        dtype=str,
        default=("centroid_flag",
                 "pixelFlags_crCenter",
                 "pixelFlags_nodataCenter",
                 "pixelFlags_interpolatedCenter",
                 "pixelFlags_saturatedCenter",
                 "pixelFlags_suspectCenter",
                 "pixelFlags_streakCenter",
                 "glint_trail"),
        doc="If `filterUnAssociatedSources` is set, exclude diaSources with "
        "these flags set before creating new diaObjects.",
    )
    maxNewDiaObjects = pexConfig.RangeField(
        dtype=float,
        default=0,
        min=0,
        doc="Maximum number of new DiaObjects to create before raising an error."
        "Set to zero to disable.",
    )
    newObjectSnrThreshold = pexConfig.RangeField(
        dtype=float,
        default=0,
        min=0,
        doc="If `filterUnAssociatedSources` is set, exclude diaSources with "
        "Abs(flux/fluxErr) less than this threshold before creating new "
        "diaObjects."
        "Set to zero to disable.",
    )
    newObjectLowReliabilitySnrThreshold = pexConfig.RangeField(
        dtype=float,
        default=0,
        min=0,
        doc="If `filterUnAssociatedSources` is set, exclude diaSources with "
        "signal-to-noise ratios less than this threshold if they have"
        " low reliability scores before creating new diaObjects."
        "Set to zero to disable.",
    )
    newObjectReliabilityThreshold = pexConfig.RangeField(
        dtype=float,
        default=0.1,
        min=0,
        max=1,
        doc="If `filterUnAssociatedSources` is set, exclude diaSources with "
        "reliability scores less than this threshold before creating new "
        "diaObjects."
        "Set to zero to disable.",
    )
    newObjectLowSnrReliabilityThreshold = pexConfig.RangeField(
        dtype=float,
        default=0.1,
        min=0,
        max=1,
        doc="If `filterUnAssociatedSources` is set, exclude diaSources with "
        "low signal-to-noise and reliability scores below this threshold "
        "before creating new diaObjects."
        "Set to zero to disable.",
    )
    newObjectMinExemptTrailLength = pexConfig.Field(
        dtype=float,
        default=10.0,
        optional=True,
        doc="If `filterUnAssociatedSources` is set, ignore the reliability "
        "score of diaSources with an accepted trail fit at least this long "
        "(pixels) when creating new diaObjects. The reliability model "
        "gives low scores to long trails, and a diaSource needs a diaObject "
        "or ssObject to be sent as an alert. "
        "Set to None to filter them by score.",
    )
    newObjectMaxExemptTemplateRatio = pexConfig.Field(
        dtype=float,
        default=0.25,
        doc="Apply `newObjectMinExemptTrailLength` only to diaSources with a "
        "templateFlux that is at most this fraction of their psfFlux. Long "
        "diaSources on brighter template flux are mostly residuals of bad "
        "subtractions.",
    )
    newObjectFluxField = pexConfig.Field(
        dtype=str,
        default="apFlux",
        doc="Name of the flux field in the standardized diaSource catalog to "
        "use for checking the signal-to-noise before creating new diaObjects.",
    )
    idGenerator = DetectorVisitIdGeneratorConfig.make_field()

    def setDefaults(self):
        self.diaCalculation.plugins = ["ap_meanPosition",
                                       "ap_firstLastDiaSourceTime",
                                       "ap_nDiaSources",
                                       "ap_meanFlux",
                                       "ap_sigmaFlux",
                                       "ap_minMaxFlux",
                                       "ap_maxSlopeFlux",
                                       "ap_meanErrFlux",
                                       "ap_meanTotFlux"]


class DiaPipelineTask(pipeBase.PipelineTask):
    """Task for loading, associating and storing Difference Image Analysis
    (DIA) Objects and Sources.
    """
    ConfigClass = DiaPipelineConfig
    _DefaultName = "diaPipe"

    def __init__(self, initInputs=None, **kwargs):
        super().__init__(**kwargs)
        self.apdb = daxApdb.Apdb.from_uri(self.config.apdb_config_url)
        self.schema = readSchemaFromApdb(self.apdb)
        # Alerts include mpc_orbits records, which the APDB does not store.
        self.schema["mpc_orbits"] = readMpcOrbitsSchema(self.apdb)
        # Fail at startup rather than after the first APDB write.
        if (self.config.doPackageAlerts and self.config.doSolarSystemAssociation
                and self.schema["mpc_orbits"] is None):
            raise ValueError(f"APDB schema file {self.apdb.getConfig().schema_file} has no mpc_orbits "
                             "table, which alerts for solar system sources require.")
        self.makeSubtask("associator")
        self.makeSubtask("diaCalculation")
        if self.config.doRunForcedMeasurement:
            self.makeSubtask("diaForcedSource")
        if self.config.doPackageAlerts:
            self.makeSubtask("alertPackager")
        if self.config.doSolarSystemAssociation:
            self.makeSubtask("solarSystemAssociator")
        if self.config.filterUnAssociatedSources:
            columns = [self.config.newObjectFluxField,
                       self.config.newObjectFluxField + "Err",
                       "reliability"]
            columns += self.config.newObjectBadFlags
            if self.config.newObjectMinExemptTrailLength is not None:
                columns += ["trailLength", "trail_flag", "templateFlux", "psfFlux"]

            missing = checkSdmSchemaColumns(self.schema, columns, "DiaSource")
            if missing:
                raise pipeBase.InvalidQuantumError("Field %s not in the DiaSource schema" % missing)

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        if self.config.input_image_type == "future":
            for name in ("diffIm", "exposure", "template"):
                inputs[name] = inputs[name].to_legacy()
        inputs["idGenerator"] = self.config.idGenerator.apply(butlerQC.quantum.dataId)
        inputs["band"] = butlerQC.quantum.dataId["band"]
        inputs["legacySolarSystemTable"] = None
        if not self.config.doSolarSystemAssociation:
            inputs["solarSystemObjectTable"] = None

        associationResults = pipeBase.Struct(
            apdbMarker=None,
            associatedDiaSources=None,
            diaForcedSources=None,
            diaObjects=None,
            associatedSsSources=None,
            unassociatedSsObjects=None,
            newDiaSources=None,
            marginalDiaSources=None,
        )
        try:
            self.run(**inputs, associationResults=associationResults)
        except pipeBase.AlgorithmError as e:
            error = pipeBase.AnnotatedPartialOutputsError.annotate(
                e,
                self,
                log=self.log
            )
            butlerQC.put(associationResults, outputRefs)
            raise error from e
        butlerQC.put(associationResults, outputRefs)

    @timeMethod
    def run(self,
            diaSourceTable,
            legacySolarSystemTable,
            diffIm,
            exposure,
            template,
            preloadedDiaObjects=None,
            preloadedDiaSources=None,
            preloadedDiaForcedSources=None,
            band=None,
            idGenerator=None,
            solarSystemObjectTable=None,
            associationResults=None):
        """Process DiaSources and DiaObjects.

        Load previous DiaObjects and their DiaSource history. Calibrate the
        values in the diaSourceCat. Associate new DiaSources with previous
        DiaObjects. Run forced photometry at the updated DiaObject locations.
        Store the results in the Alert Production Database (Apdb).

        Parameters
        ----------
        diaSourceTable : `pandas.DataFrame`
            Newly detected DiaSources.
        legacySolarSystemTable : `pandas.DataFrame`
            Not used
        diffIm : `lsst.afw.image.ExposureF`
            Difference image exposure in which the sources in ``diaSourceCat``
            were detected.
        exposure : `lsst.afw.image.ExposureF`
            Calibrated exposure differenced with a template to create
            ``diffIm``.
        template : `lsst.afw.image.ExposureF`
            Template exposure used to create diffIm.
        preloadedDiaObjects : `pandas.DataFrame`, optional
            Previously detected DiaObjects, loaded from the APDB.
            `None` if ``doReloadAllApdbCatalogs`` is set.
        preloadedDiaSources : `pandas.DataFrame`, optional
            Previously detected DiaSources, loaded from the APDB. None if
            ``doReloadDiaSources`` or ``doReloadAllApdbCatalogs`` is set.
        preloadedDiaForcedSources : `pandas.DataFrame`, optional
            Catalog of previously detected forced DiaSources, from the APDB.
            `None` if ``doReloadAllApdbCatalogs`` is set.
        band : `str`
            The band in which the new DiaSources were detected. Required,
            despite the `None` default.
        idGenerator : `lsst.meas.base.IdGenerator`
            Object that generates source IDs and random number generator seeds.
            Required, despite the `None` default.
        solarSystemObjectTable : `astropy.table.Table`, optional
            Preloaded Solar System objects expected to be visible in the image.
        associationResults : `lsst.pipe.base.Struct`, optional
            Result struct that is modified to allow saving of partial outputs
            for some failure conditions. If the task completes successfully,
            this is also returned.

        Returns
        -------
        associationResults : `lsst.pipe.base.Struct`
            Results struct with components.

            - ``apdbMarker`` : Marker dataset to store in the Butler indicating
              that this ccdVisit has completed successfully.
              (`lsst.dax.apdb.ApdbConfig`)
            - ``associatedDiaSources`` : Catalog of newly associated
              DiaSources. (`pandas.DataFrame`)
            - ``diaForcedSources`` : Catalog of new and previously detected
              forced DiaSources. (`pandas.DataFrame`)
            - ``diaObjects`` : Updated table of DiaObjects. (`pandas.DataFrame`)
            - ``associatedSsSources`` : Catalog of ssSource records.
              (`pandas.DataFrame`)

        Raises
        ------
        RuntimeError
            Raised if duplicate DiaObjects or duplicate DiaSources are found.
        ValueError
            Raised if ``band`` or ``idGenerator`` is `None`.
        """
        # These default to `None` only so that the preloaded catalogs, which
        # precede them, can be omitted.
        if band is None:
            raise ValueError("band is required.")
        if idGenerator is None:
            raise ValueError("idGenerator is required.")

        if associationResults is None:
            associationResults = pipeBase.Struct()
        self._validateExposure(exposure, "Science")
        self._validateExposure(diffIm, "Difference")
        self._validateExposure(template, "Template")

        # Accept either legacySolarSystemTable or optional solarSystemObjectTable.
        if legacySolarSystemTable is not None and solarSystemObjectTable is None:
            solarSystemObjectTable = Table.from_pandas(legacySolarSystemTable)
        region = getRegion(exposure)
        if self.config.doReloadDiaObjects or self.config.doReloadAllApdbCatalogs:
            try:
                preloadedDiaObjects = self.loadRefreshedDiaObjects(region, preloadedDiaObjects)
            except Exception as e:
                if self.config.doReloadAllApdbCatalogs:
                    # We can't continue if the diaObjects were not loaded and
                    # ``doReloadAllApdbCatalogs`` is set, because there will be
                    # no preloaded diaObjects to fall back on.
                    raise
                self.log.warning("Error encountered while attempting to load "
                                 "the latest diaObjects from the APDB. Processing "
                                 "will continue with only the diaObjects from "
                                 "preload.", exc_info=e)
            finally:
                self.metadata["loadDiaObjectsDuration"] = duration_from_timeMethod(
                    self.metadata, "loadRefreshedDiaObjects", clock="Utc"
                )
                self.log.verbose("Re-loading DiaObjects: Took %.4f seconds",
                                 self.metadata["loadDiaObjectsDuration"])

        else:
            self.metadata["loadDiaObjectsDuration"] = -1

        # The metadata time records must use the same names as
        # LoadDiaCatalogsTask to keep the metrics upload consistent.
        visitTime = exposure.visitInfo.date.toAstropy()
        if self.config.doReloadDiaSources or self.config.doReloadAllApdbCatalogs:
            try:
                preloadedDiaSources = self.loadRefreshedDiaSources(region, preloadedDiaObjects, visitTime)
            finally:
                self.metadata["loadDiaSourcesDuration"] = duration_from_timeMethod(
                    self.metadata, "loadRefreshedDiaSources", clock="Utc"
                )
                self.log.verbose("Re-loading DiaSources: Took %.4f seconds",
                                 self.metadata["loadDiaSourcesDuration"])
        else:
            self.metadata["loadDiaSourcesDuration"] = -1

        if self.config.doReloadAllApdbCatalogs:
            try:
                preloadedDiaForcedSources = self.loadRefreshedDiaForcedSources(
                    region, preloadedDiaObjects, visitTime)
            finally:
                self.metadata["loadDiaForcedSourcesDuration"] = duration_from_timeMethod(
                    self.metadata, "loadRefreshedDiaForcedSources", clock="Utc"
                )
                self.log.verbose("Re-loading DiaForcedSources: Took %.4f seconds",
                                 self.metadata["loadDiaForcedSourcesDuration"])
        else:
            self.metadata["loadDiaForcedSourcesDuration"] = -1

        self.checkTableIndex(preloadedDiaSources, index=["diaObjectId", "band", "diaSourceId"])
        self.checkTableIndex(preloadedDiaObjects, index="diaObjectId")
        self.checkTableIndex(preloadedDiaForcedSources, index=["diaObjectId", "diaForcedSourceId"])

        # Alerts include the DiaSource history, so check that it has every
        # column they require while the image can still be retried.
        if self.config.doPackageAlerts and not preloadedDiaSources.empty:
            missing = self.alertPackager.findMissingDiaSourceColumns(preloadedDiaSources)
            if missing:
                raise ValueError(
                    "Aborting before writing to the APDB: the DiaSource history lacks columns that "
                    f"alerts require: {', '.join(missing)}. It may predate these columns in the APDB schema."
                )

        if not preloadedDiaObjects.empty:
            # Include a small buffer outside the image so that we can associate sources near the edge
            diaObjects, _ = self.purgeDiaObjects(diffIm.getBBox(), diffIm.getWcs(), preloadedDiaObjects,
                                                 buffer=self.config.imagePixelMargin)
        else:
            self.log.info("Preloaded DiaObject table is empty.")
            diaObjects = preloadedDiaObjects

        # Associate DiaSources with DiaObjects
        assocResults = self.associateDiaSources(diaSourceTable, solarSystemObjectTable, diffIm, diaObjects)

        # Set unassociated diaObjectIds and ssObjectIds to NULL, and convert to SDM schema format
        standardizedAssociatedDiaSources = self.standardizeDataFrame(
            assocResults.associatedDiaSources,
            "DiaSource",
            nullColumns=["diaObjectId", "ssObjectId"]
        )

        # Merge associated diaSources
        mergedDiaSourceHistory, mergedDiaObjects, updatedDiaObjectIds = self.mergeAssociatedCatalogs(
            preloadedDiaSources,
            assocResults.associatedDiaSources,
            diaObjects,
            assocResults.newDiaObjects,
            diffIm
        )

        # Compute DiaObject Summary statistics from their full DiaSource
        # history.
        diaCalResult = self.diaCalculation.run(
            mergedDiaObjects,
            mergedDiaSourceHistory,
            updatedDiaObjectIds,
            self.config.validBands)
        updatedDiaObjects = convertDataFrameToSdmSchema(self.schema, diaCalResult.updatedDiaObjects,
                                                        tableName="DiaObject", skipIndex=True)

        # Test for duplication in the updated DiaObjects.
        if self.testDataFrameIndex(diaCalResult.diaObjectCat):
            raise RuntimeError(
                "Duplicate DiaObjects (loaded + updated) created after "
                "DiaCalculation. This is unexpected behavior and should be "
                "reported. Exiting.")
        if self.testDataFrameIndex(updatedDiaObjects):
            raise RuntimeError(
                "Duplicate DiaObjects (updated) created after "
                "DiaCalculation. This is unexpected behavior and should be "
                "reported. Exiting.")

        # Forced source measurement
        if self.config.doRunForcedMeasurement:
            diaObjectsForced = self._selectGoodDiaObjects(diaCalResult.diaObjectCat, mergedDiaSourceHistory)
            diaForcedSources = self.runForcedMeasurement(
                diaObjectsForced, updatedDiaObjects, exposure, diffIm, idGenerator
            )
            forcedSourceHistoryThreshold = self.diaForcedSource.config.historyThreshold
        else:
            # alertPackager needs correct columns
            diaForcedSources = makeEmptyForcedSourceTable(self.schema)
            forcedSourceHistoryThreshold = 0

        # Write results to Alert Production Database (APDB)
        try:
            validityStart = self.writeToApdb(updatedDiaObjects, standardizedAssociatedDiaSources,
                                             diaForcedSources)
        finally:
            self.metadata["writeToApdbDuration"] = duration_from_timeMethod(self.metadata, "writeToApdb",
                                                                            clock="Utc")
            # A single log message is easier for Loki to parse than timeMethod's start+end pairs.
            self.log.verbose("writeToApdb: Took %.4f seconds", self.metadata["writeToApdbDuration"])

        # For historical reasons, apdbMarker is a Config even if it's not meant to be read.
        # A default Config is the cheapest way to satisfy the storage class.
        associationResults.apdbMarker = pexConfig.Config()
        associationResults.associatedDiaSources = assocResults.associatedDiaSources
        associationResults.diaForcedSources = diaForcedSources
        associationResults.diaObjects = diaCalResult.diaObjectCat
        associationResults.unassociatedSsObjects = assocResults.unassociatedSsObjects
        associationResults.newDiaSources = assocResults.newDiaSources
        associationResults.marginalDiaSources = assocResults.marginalDiaSources

        # Catch *any* error after we have updated the APDB
        try:
            associatedSsSources = assocResults.associatedSsSources
            associatedSsSourcesPlusMpcorb = None
            if associatedSsSources is not None:
                mpcorbColumns = [col for col in associatedSsSources.columns if col[:7] == 'MPCORB_']
                associatedSsSourceMpcorb = associatedSsSources[mpcorbColumns].copy()
                associatedSsSources = self.standardizeTable(associatedSsSources, "SSSource", nullColumns=[])
                associatedSsSourcesPlusMpcorb = associatedSsSources.copy()
                for mpcorbColumn in mpcorbColumns:
                    associatedSsSourcesPlusMpcorb[mpcorbColumn] = associatedSsSourceMpcorb[mpcorbColumn]
            associationResults.associatedSsSources = associatedSsSources

            # patch the otherwise-empty validityStart field for the alerts
            updatedDiaObjects['validityStartMjdTai'] = validityStart.get(system=DateTime.MJD,
                                                                         scale=DateTime.TAI)

            # Package alerts
            if self.config.doPackageAlerts:
                # Append new forced sources to the full history
                diaForcedSourcesFull = self.mergeCatalogs(preloadedDiaForcedSources, diaForcedSources,
                                                          tableName="DiaForcedSource")
                if self.testDataFrameIndex(diaForcedSourcesFull):
                    self.log.warning(
                        "Duplicate DiaForcedSources created after merge with "
                        "history and new sources. This may cause downstream "
                        "problems. Dropping duplicates.")
                    # Drop duplicates via index and keep the first appearance.
                    diaForcedSourcesFull = diaForcedSourcesFull[
                        ~diaForcedSourcesFull.index.duplicated(keep="first")]

                self.alertPackager.run(assocResults.associatedDiaSources,
                                       updatedDiaObjects,
                                       preloadedDiaSources,
                                       diaForcedSourcesFull,
                                       diffIm,
                                       exposure,
                                       template,
                                       ssSrc=associatedSsSourcesPlusMpcorb,
                                       doRunForcedMeasurement=self.config.doRunForcedMeasurement,
                                       forcedSourceHistoryThreshold=forcedSourceHistoryThreshold,
                                       schema=self.schema,
                                       )
        except Exception as e:
            # Catch *any* error after we have updated the APDB
            raise PostApdbUpdateError(errorMsg=repr(e)) from e

        return associationResults

    def _validateExposure(self, exposure, label):
        """Validate exposure metadata early to avoid failures after updating
        the APDB.

        Parameters
        ----------
        exposure : `lsst.afw.image.ExposureF`
            Calibrated science image that was subtracted.  Corresponds to the
            ``exposure`` Butler connection (``{fakesType}calexp``).
        label : `str`
            Specification of the image being validated, for logging messages.

        Raises
        ------
        ValueError
            Raised when any required metadata field is missing or invalid.
        """
        errors = []

        photo_calib = exposure.getPhotoCalib()
        if photo_calib is None:
            errors.append(
                f"{label}: PhotoCalib is None; flux-to-nJy calibration "
                "in alert packaging will fail."
            )
        else:
            mean = photo_calib.getCalibrationMean()
            if not np.isfinite(mean) or mean <= 0.0:
                errors.append(
                    f"{label}: PhotoCalib calibration mean is {mean!r}; "
                    "must be a finite, positive value."
                )

        if exposure.getWcs() is None:
            errors.append(
                f"{label}: WCS is None; sky-to-pixel projection and "
                "DIA Object association will fail."
            )

        # Skip visitInfo checks for the template
        if label != "Template":
            visit_info = exposure.getInfo().getVisitInfo()
            if visit_info is None:
                errors.append(
                    f"{label}: VisitInfo is None; observation time, pointing, "
                    "rotation angle, and exposure duration are unavailable."
                )
            else:
                obs_date = visit_info.getDate()
                if not obs_date.isValid():
                    errors.append(
                        f"{label}: VisitInfo.date is invalid."
                    )

                # boresightRaDec — written to APDB rows and alert payloads.
                boresight = visit_info.getBoresightRaDec()
                ra_deg = boresight.getRa().asDegrees()
                dec_deg = boresight.getDec().asDegrees()
                if not np.isfinite(ra_deg) or not np.isfinite(dec_deg):
                    errors.append(
                        f"{label}: VisitInfo.boresightRaDec contains NaN "
                        f"(RA={ra_deg}, Dec={dec_deg}); pointing metadata "
                        "is missing or corrupt."
                    )

                rot_deg = visit_info.getBoresightRotAngle().asDegrees()
                if not np.isfinite(rot_deg):
                    errors.append(
                        f"{label}: VisitInfo.boresightRotAngle is NaN; the "
                        "ROTPA keyword will be corrupt in all alert cutout "
                        "FITS headers."
                    )

        filter_label = exposure.getFilter()
        if filter_label is None:
            errors.append(
                f"{label}: filter label is None."
            )
        else:
            band = filter_label.bandLabel if filter_label.hasBandLabel() else ""
            if not band:
                errors.append(
                    f"{label}: filter label carries no band name."
                )

        bbox = exposure.getBBox()
        if bbox.getWidth() <= 0 or bbox.getHeight() <= 0:
            errors.append(
                f"{label}: bounding box is empty "
                f"({bbox.getWidth()}×{bbox.getHeight()} px); the "
                "readout or ISR step may have failed."
            )

        if exposure.getPsf() is None:
            errors.append(
                f"{label}: PSF model is None."
            )

        if errors:
            detail = "\n  ".join(errors)
            raise ValueError(
                "Input exposure metadata is invalid; aborting before any "
                "APDB writes to prevent non-recoverable data corruption:\n  "
                + detail
            )

    def _selectGoodDiaObjects(self, diaObjects, diaSources):
        """
        Extract a subset of diaObjects with multiple associated diaSources that
        pass selection requirements.
        """
        n_history = self.diaForcedSource.config.historyThreshold
        required_columns = ["reliability", "trailLength"]
        for col in required_columns:
            if col not in diaSources.columns:
                raise RuntimeError("Required column '%s' missing from diaSource table." % col)

        rel_ok = diaSources["reliability"] >= self.config.forcedReliabilityThreshold
        # A DiaSource without a trail length is not trailed.
        trailLength = diaSources["trailLength"].to_numpy(dtype=float, na_value=np.nan)
        trailed_ok = ~(trailLength > self.config.forcedTrailLengthThreshold)
        badFlags = [f for f in self.config.forcedBadFlags if f in diaSources.columns]
        if badFlags:
            self.log.info("Excluding diaSources with %s flags set when calculating"
                          " diaObject history for forced photometry." % badFlags)
        # Exclude rows where ANY bad flag is True.
        # If bad flag columns can contain NA, treat NA as True (i.e.,  bad) via fillna(True).
        bad_any = diaSources[badFlags].fillna(True).any(axis=1)
        mask = rel_ok & trailed_ok & ~bad_any
        ids = diaSources.index.get_level_values("diaObjectId")[mask]

        # Count occurrences in diaSource
        counts = pd.Series(ids, copy=False).value_counts()

        # IDs that exceed threshold
        keep_ids = counts[counts >= n_history].index

        # Since diaObject index is unique, direct index filtering is safe and efficient
        return diaObjects.loc[diaObjects.index.intersection(keep_ids)]

    def createNewDiaObjects(self, unassociatedDiaSources, pixelScale):
        """Loop through the set of DiaSources and create new DiaObjects
        for unassociated DiaSources.

        Parameters
        ----------
        unassociatedDiaSources : `pandas.DataFrame`
            Set of DiaSources to create new DiaObjects from.
        pixelScale : `float`
            Pixel scale of the difference image (arcseconds/pixel).

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            Results struct containing:

            - diaSources : `pandas.DataFrame`
                DiaSource catalog with updated DiaObject ids.
            - newDiaObjects : `pandas.DataFrame`
                Newly created DiaObjects from the unassociated DiaSources.
            - nNewDiaObjects : `int`
                Number of newly created diaObjects.
            - marginalDiaSources : `pandas.DataFrame`
                Unassociated diaSources with low signal-to-noise and/or
                reliability, which are excluded from the new DiaObjects.
        """
        marginalDiaSources = make_empty_catalog(self.schema, tableName="DiaSource")
        if len(unassociatedDiaSources) == 0:
            newDiaObjects = make_empty_catalog(self.schema, tableName="DiaObject")
        else:
            if self.config.filterUnAssociatedSources:
                results = self.filterSources(unassociatedDiaSources, pixelScale)
                unassociatedDiaSources = results.goodSources
                marginalDiaSources = results.badSources
            unassociatedDiaSources["diaObjectId"] = unassociatedDiaSources["diaSourceId"]
            newDiaObjects = convertDataFrameToSdmSchema(self.schema, unassociatedDiaSources,
                                                        tableName="DiaObject", skipIndex=True)
        self.metadata["nRejectedNewDiaObjects"] = len(marginalDiaSources)
        return pipeBase.Struct(diaSources=unassociatedDiaSources,
                               newDiaObjects=newDiaObjects,
                               nNewDiaObjects=len(newDiaObjects),
                               marginalDiaSources=marginalDiaSources)

    def filterSources(self, sources, pixelScale, snrThreshold=None, lowReliabilitySnrThreshold=None,
                      reliabilityThreshold=None, lowSnrReliabilityThreshold=None, badFlags=None):
        """Select good sources out of a catalog.

        The reliability thresholds do not apply to trailed sources at least
        ``config.newObjectMinExemptTrailLength`` pixels long, unless they are on
        bright template flux.

        Parameters
        ----------
        sources : `pandas.DataFrame`
            Set of DiaSources to check.
        pixelScale : `float`
            Pixel scale of the difference image (arcseconds/pixel).
        snrThreshold : `float`, optional
            The minimum signal to noise diaSource to make a new diaObject.
            Included for unit tests. Uses the task config value if not set.
        lowReliabilitySnrThreshold : `float`, optional
            Use ``lowSnrReliabilityThreshold`` as the reliability threshold for
            diaSources with ``snrThreshold`` < SNR < ``lowReliabilitySnrThreshold``
            Included for unit tests. Uses the task config value if not set.
        reliabilityThreshold : `float`, optional
            The minimum reliability score diaSource to make a new diaObject
            Included for unit tests. Uses the task config value if not set.
        lowSnrReliabilityThreshold : `float`, optional
            Use ``lowSnrReliabilityThreshold`` as the reliability threshold for
            diaSources with ``snrThreshold`` < SNR < ``lowReliabilitySnrThreshold``
            Included for unit tests. Uses the task config value if not set.
        badFlags : `list` of `str`, optional
            Do not create new diaObjects for any diaSource with any of these
            flags set.
            Included for unit tests. Uses the task config value if not set.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            Results struct containing:

            - goodSources : `pandas.DataFrame`
                Subset of the input sources that pass all checks.
            - badSources : `pandas.DataFrame`
                Subset of the input sources that fail any check.
        """
        if snrThreshold is None:
            snrThreshold = self.config.newObjectSnrThreshold
        if lowReliabilitySnrThreshold is None:
            lowReliabilitySnrThreshold = self.config.newObjectLowReliabilitySnrThreshold
        if reliabilityThreshold is None:
            reliabilityThreshold = self.config.newObjectReliabilityThreshold
        if lowSnrReliabilityThreshold is None:
            lowSnrReliabilityThreshold = self.config.newObjectLowSnrReliabilityThreshold
        if badFlags is None:
            badFlags = self.config.newObjectBadFlags
        flagged = sources[badFlags].fillna(False).any(axis=1)
        fluxField = self.config.newObjectFluxField
        fluxErrField = fluxField + "Err"
        signalToNoise = np.abs(np.array(sources[fluxField]/sources[fluxErrField]))
        reliability = np.array(sources['reliability'])
        exempt = np.zeros(len(sources), dtype=bool)
        if self.config.newObjectMinExemptTrailLength is not None:
            trailLength, templateFlux, psfFlux = (sources[name].to_numpy(dtype=float, na_value=np.nan)
                                                  for name in ("trailLength", "templateFlux", "psfFlux"))
            # trailLength is in arcseconds.
            exempt = ((trailLength/pixelScale >= self.config.newObjectMinExemptTrailLength)
                      & (templateFlux <= self.config.newObjectMaxExemptTemplateRatio*psfFlux)
                      & ~sources["trail_flag"].astype("boolean").fillna(True).to_numpy(dtype=bool))
        nFlagged = np.count_nonzero(flagged)
        if nFlagged > 0:
            self.log.info("Not creating new diaObjects for %i unassociated diaSources due to flags", nFlagged)

        if snrThreshold > 0:
            snr_flag = signalToNoise < snrThreshold
            self.log.info("Not creating new diaObjects for %i unassociated diaSources due to %sFlux"
                          " signal to noise < %f",
                          np.sum(snr_flag), fluxField, snrThreshold)
            flagged |= snr_flag
        if reliabilityThreshold > 0:
            reliability_flag = (reliability < reliabilityThreshold) & ~exempt
            self.log.info("Not creating new diaObjects for %i unassociated diaSources due to "
                          "reliability<%f",
                          np.sum(reliability_flag), reliabilityThreshold)
            flagged |= reliability_flag
        if min(lowReliabilitySnrThreshold, lowSnrReliabilityThreshold) > 0:
            # Only run the combined test if both thresholds are greater than zero
            lowSnrReliability_flag = ((signalToNoise < lowReliabilitySnrThreshold)
                                      & (reliability < lowSnrReliabilityThreshold)
                                      & ~exempt)
            self.log.info("Not creating new diaObjects for %i unassociated diaSources due to %sFlux"
                          " signal to noise < %f combined with reliability< %f",
                          np.sum(lowSnrReliability_flag),
                          fluxField,
                          lowReliabilitySnrThreshold,
                          lowSnrReliabilityThreshold)
            flagged |= lowSnrReliability_flag

        if np.count_nonzero(~flagged) > 0:
            goodSources = sources[~flagged].copy(deep=True)
        else:
            goodSources = make_empty_catalog(self.schema, tableName="DiaSource")
        if np.count_nonzero(flagged) > 0:
            badSources = sources[flagged].copy(deep=True)
        else:
            badSources = make_empty_catalog(self.schema, tableName="DiaSource")
        return pipeBase.Struct(goodSources=goodSources,
                               badSources=badSources
                               )

    @timeMethod
    def associateDiaSources(self, diaSourceTable, solarSystemObjectTable, diffIm, diaObjects):
        """Associate DiaSources with DiaObjects.

        Associate new DiaSources with existing DiaObjects. Create new
        DiaObjects fron unassociated DiaSources. Index DiaSource catalogue
        after associations. Append new DiaObjects and DiaSources to their
        previous history. Test for DiaSource and DiaObject duplications.
        Compute DiaObject Summary statistics from their full DiaSource
        history. Test for duplication in the updated DiaObjects.

        Parameters
        ----------
        diaSourceTable : `pandas.DataFrame`
            Newly detected DiaSources.
        solarSystemObjectTable : `astropy.table.Table`
            Preloaded Solar System objects expected to be visible in the image.
        diffIm : `lsst.afw.image.ExposureF`
            Difference image exposure in which the sources in ``diaSourceCat``
            were detected.
        diaObjects : `pandas.DataFrame`
            Table of DiaObjects from preloaded DiaObjects.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            Results struct containing:

            - associatedDiaSources : `pandas.DataFrame`
                Associated DiaSources with DiaObjects.
            - newDiaObjects : `pandas.DataFrame`
                Table of new DiaObjects after association.
            - associatedSsSources : `astropy.table.Table`
                Table of new ssSources after association.
            - unassociatedSsObjects : `astropy.table.Table`
                Table of expected ssSources that were not associated with a
                diaSource.
            - newDiaSources : `pandas.DataFrame`
                Subset of `associatedDiaSources` consisting of only the
                unassociated diaSources that were added as new diaObjects.
            - marginalDiaSources : `pandas.DataFrame`
                Unassociated diaSources with marginal detections, which were
                removed from `associatedDiaSources` and were not added as new
                diaObjects.
        """
        associatedCatalogs = []
        # First associate diaSources with known asteroids
        if self.config.doSolarSystemAssociation and solarSystemObjectTable is not None:
            ssoAssocResult = self.solarSystemAssociator.run(
                Table.from_pandas(diaSourceTable),
                solarSystemObjectTable,
                diffIm.visitInfo,
                diffIm.getBBox(),
                diffIm.wcs
            )
            nTotalSsObjects = ssoAssocResult.nTotalSsObjects
            nAssociatedSsObjects = ssoAssocResult.nAssociatedSsObjects
            associatedSsSources = ssoAssocResult.associatedSsSources
            unassociatedSsObjects = ssoAssocResult.unassociatedSsObjects
            if len(ssoAssocResult.ssoAssocDiaSources) > 0:
                associatedCatalogs.append(ssoAssocResult.ssoAssocDiaSources.to_pandas())
            if len(ssoAssocResult.unAssocDiaSources) > 0:
                # If the table is empty then converting time fields to pandas
                # will raise an error. Pass in an empty Dataframe in that case.
                unAssocSSDiaSources = ssoAssocResult.unAssocDiaSources.to_pandas()
            else:
                unAssocSSDiaSources = make_empty_catalog(self.schema, tableName="DiaSource")
        else:
            unAssocSSDiaSources = diaSourceTable
            nTotalSsObjects = 0
            nAssociatedSsObjects = 0
            associatedSsSources = None
            unassociatedSsObjects = None
        # Associate new DiaSources with existing DiaObjects.
        assocResults = self.associator.run(unAssocSSDiaSources, diaObjects, schema=self.schema)
        pixelScale = diffIm.wcs.getPixelScale(diffIm.getBBox().getCenter()).asArcseconds()
        createResults = self.createNewDiaObjects(assocResults.unAssocDiaSources, pixelScale)

        if not assocResults.matchedDiaSources.empty:
            associatedCatalogs.append(assocResults.matchedDiaSources)
        if not createResults.diaSources.empty:
            associatedCatalogs.append(createResults.diaSources)
        if len(associatedCatalogs) == 0:
            associatedDiaSources = make_empty_catalog(self.schema, tableName="DiaSource")
        else:
            # Standardize each component to the schema before concatinating, so
            # that type mis-matches are fixed as early as possible.
            associatedDiaSources = pd.concat(
                [convertDataFrameToSdmSchema(self.schema, df, tableName="DiaSource", skipIndex=True)
                 for df in associatedCatalogs])

        self._add_association_meta_data(assocResults.nUpdatedDiaObjects,
                                        assocResults.nUnassociatedDiaObjects,
                                        createResults.nNewDiaObjects,
                                        nTotalSsObjects,
                                        nAssociatedSsObjects)
        self.log.info("%i updated and %i unassociated diaObjects. Creating %i new diaObjects"
                      " and dropping %i marginal diaSources.",
                      assocResults.nUpdatedDiaObjects,
                      assocResults.nUnassociatedDiaObjects,
                      createResults.nNewDiaObjects,
                      len(createResults.marginalDiaSources),
                      )
        if createResults.nNewDiaObjects > self.config.maxNewDiaObjects > 0:
            raise TooManyDiaObjectsError(nNewDiaObjects=createResults.nNewDiaObjects,
                                         threshold=self.config.maxNewDiaObjects)
        return pipeBase.Struct(associatedDiaSources=associatedDiaSources,
                               newDiaObjects=createResults.newDiaObjects,
                               associatedSsSources=associatedSsSources,
                               unassociatedSsObjects=unassociatedSsObjects,
                               newDiaSources=createResults.diaSources,
                               marginalDiaSources=createResults.marginalDiaSources
                               )

    def standardizeDataFrame(self, dataFrame, tableName, nullColumns=None):
        """Convert a catalog to SDM schema format with NULL ID values

        Parameters
        ----------
        dataFrame : `pandas.DataFrame`
            The catalog to standardize/convert
        tableName : `str`
            Schema name of table to which this dataFrame should be standardized
        nullColumns : `list` of `str`, optional
            List of column names to check for default values of 0 that should be
            replaced with `NULL`.


        Returns
        -------
        standardizedAssociatedDiaSources : pandas.DataFrame
            The standardized DiaSource catalog
        """
        standardizedDataFrame = convertDataFrameToSdmSchema(self.schema,
                                                            dataFrame,
                                                            tableName=tableName,
                                                            skipIndex=True)

        def _setNullColumn(dataframe, colName):
            """Set specified columns with default values of 0 to NULL."""
            dataframe.loc[dataframe[colName] == 0, colName] = pd.NA

        if nullColumns is not None:
            for colName in nullColumns:
                _setNullColumn(standardizedDataFrame, colName)
        return standardizedDataFrame

    def standardizeTable(self, table, tableName, nullColumns=None):
        """Convert a catalog to SDM schema format with NULL ID values

        Parameters
        ----------
        table : `astropy.table.Table`
            The catalog to standardize/convert
        tableName : `str`
            Schema name of table to which this dataFrame should be standardized
        nullColumns : `list` of `str`, optional
            List of column names to check for default values of 0 that should be
            replaced with `NULL`.


        Returns
        -------
        standardizedAssociatedDiaSources : pandas.DataFrame
            The standardized DiaSource catalog
        """
        dataFrame = table.to_pandas()
        standardizedDataFrame = self.standardizeDataFrame(dataFrame, tableName, nullColumns=nullColumns)
        return standardizedDataFrame

    @timeMethod
    def mergeAssociatedCatalogs(self, preloadedDiaSources, associatedDiaSources, diaObjects, newDiaObjects,
                                diffIm):
        """Merge the associated diaSource and diaObjects to their previous history.

        Parameters
        ----------
        preloadedDiaSources : `pandas.DataFrame`
            Previously detected DiaSources, loaded from the APDB.
        associatedDiaSources : `pandas.DataFrame`
            Associated DiaSources with DiaObjects.
        diaObjects : `pandas.DataFrame`
            Table of  DiaObjects from preloaded DiaObjects.
        newDiaObjects : `pandas.DataFrame`
            Table of new DiaObjects after association.

        Raises
        ------
        RuntimeError
            Raised if duplicate DiaObjects or duplicate DiaSources are found.

        Returns
        -------
        mergedDiaSourceHistory : `pandas.DataFrame`
            The combined catalog, with all of the rows from preloadedDiaSources
            catalog ordered before the rows of associatedDiaSources catalog.
        mergedDiaObjects : `pandas.DataFrame`
            Table of new DiaObjects merged with their history.
        updatedDiaObjectIds : `numpy.Array`
            Object Id's from associated diaSources.
        """
        # Index the DiaSource catalog for this visit after all associations
        # have been made.
        updatedDiaObjectIds = associatedDiaSources["diaObjectId"][
            associatedDiaSources["diaObjectId"] != 0].to_numpy()
        associatedDiaSources.set_index(["diaObjectId",
                                        "band",
                                        "diaSourceId"],
                                       drop=False,
                                       inplace=True)

        # Append new DiaObjects and DiaSources to their previous history.
        if diaObjects.empty:
            mergedDiaObjects = newDiaObjects.set_index("diaObjectId", drop=False)
        elif not newDiaObjects.empty:
            mergedDiaObjects = pd.concat(
                [diaObjects,
                 newDiaObjects.set_index("diaObjectId", drop=False)],
                sort=True)
        else:
            mergedDiaObjects = diaObjects

        # Exclude any objects that are off the image after association.
        mergedDiaObjects, updatedDiaObjectIds = self.purgeDiaObjects(diffIm.getBBox(), diffIm.getWcs(),
                                                                     mergedDiaObjects,
                                                                     diaObjectIds=updatedDiaObjectIds,
                                                                     buffer=-1)
        if self.testDataFrameIndex(mergedDiaObjects):
            raise RuntimeError(
                "Duplicate DiaObjects created after association. This is "
                "likely due to re-running data with an already populated "
                "Apdb. If this was not the case then there was an unexpected "
                "failure in Association while matching and creating new "
                "DiaObjects and should be reported. Exiting.")

        mergedDiaSourceHistory = self.mergeCatalogs(preloadedDiaSources, associatedDiaSources,
                                                    tableName="DiaSource")

        # Test for DiaSource duplication first. If duplicates are found,
        # this likely means this is duplicate data being processed and sent
        # to the Apdb.
        if self.testDataFrameIndex(mergedDiaSourceHistory):
            raise RuntimeError(
                "Duplicate DiaSources found after association and merging "
                "with history. This is likely due to re-running data with an "
                "already populated Apdb. If this was not the case then there "
                "was an unexpected failure in Association while matching "
                "sources to objects, and should be reported. Exiting.")
        # Finally, update the diaObject table with the number of associated diaSources
        mergedUpdatedDiaObjects = self.updateObjectTable(mergedDiaObjects, mergedDiaSourceHistory)
        return (mergedDiaSourceHistory, mergedUpdatedDiaObjects, updatedDiaObjectIds)

    @timeMethod
    def runForcedMeasurement(self, diaObjects, updatedDiaObjects, exposure, diffIm, idGenerator):
        """Forced Source Measurement

        Forced photometry on the difference and calibrated exposures using the
        new and updated DiaObject locations.

        Parameters
        ----------
        diaObjects : `pandas.DataFrame`
            Catalog of DiaObjects.
        updatedDiaObjects : `pandas.DataFrame` or `None`
            Not used.
        exposure : `lsst.afw.image.ExposureF`
            Calibrated exposure differenced with a template to create
            ``diffIm``.
        diffIm : `lsst.afw.image.ExposureF`
            Difference image exposure in which the sources in ``diaSourceCat``
            were detected.
        idGenerator : `lsst.meas.base.IdGenerator`
            Object that generates source IDs and random number generator seeds.

        Returns
        -------
        diaForcedSources : `pandas.DataFrame`
            Catalog of calibrated forced photometered fluxes on both the
            difference and direct images at DiaObject locations.
        """
        # Force photometer on the Difference and Calibrated exposures using
        # the new and updated DiaObject locations.
        diaForcedSources = self.diaForcedSource.run(
            diaObjects,
            None,
            exposure,
            diffIm,
            idGenerator=idGenerator)
        self.log.info(f"Updating {len(diaForcedSources)} diaForcedSources in the APDB")
        diaForcedSources = convertDataFrameToSdmSchema(self.schema, diaForcedSources,
                                                       tableName="DiaForcedSource", skipIndex=True)
        return diaForcedSources

    @timeMethod
    def loadRefreshedDiaObjects(self, region, preloadedDiaObjects=None):
        """Load DiaObjects from the Apdb based on their HTM location.

        Parameters
        ----------
        region : `sphgeom.Region`
            Region containing the current exposure to load diaObjects from the
            APDB.
        preloadedDiaObjects : `pandas.DataFrame`, optional
            Previously detected DiaObjects, loaded from the APDB. `None` if
            the preloaded catalogs are not available.

        Returns
        -------
        diaObjects : `pandas.DataFrame`
            DiaObjects loaded from the Apdb that are within the area defined
            by ``region``.
        """
        refreshedDiaObjects = loadDiaObjectsFromApdb(self.apdb, self._paddedRegion(region), self.schema,
                                                     self.log)
        if preloadedDiaObjects is None:
            return refreshedDiaObjects

        refreshedIsInPreloaded = refreshedDiaObjects.index.isin(preloadedDiaObjects.index)
        preloadedIsInRefreshed = preloadedDiaObjects.index.isin(refreshedDiaObjects.index)
        nUniqueRefreshed = (~refreshedIsInPreloaded).sum()
        nUniquePreloaded = (~preloadedIsInRefreshed).sum()
        if nUniqueRefreshed > 0:
            self.log.info("Reloading the diaObject table during association yielded "
                          "an additional %d objects over the %d preloaded diaObjects.",
                          nUniqueRefreshed, len(preloadedDiaObjects))
        if nUniquePreloaded == 0:
            return refreshedDiaObjects
        # ap_verify CI datasets ship a preloaded diaObject catalog
        # alongside an empty APDB, so some preloaded objects may not
        # appear in the refresh. Combine the two, giving precedence to
        # refreshed entries on overlap so that updated column values are
        # not silently discarded when the refresh adds no new ids.
        return pd.concat([refreshedDiaObjects, preloadedDiaObjects.loc[~preloadedIsInRefreshed]])

    @timeMethod
    def loadRefreshedDiaSources(self, region, diaObjects, visitTime):
        """Load the DiaSource history from the Apdb.

        Parameters
        ----------
        region : `sphgeom.Region`
            Region containing the current exposure to load the history from
            the APDB.
        diaObjects : `pandas.DataFrame`
            DiaObjects to load the history for, indexed by ``diaObjectId``.
        visitTime : `astropy.time.Time`
            Time of the current visit.

        Returns
        -------
        diaSources : `pandas.DataFrame`
            DiaSource history loaded from the Apdb, indexed by
            ``diaObjectId``, ``band``, and ``diaSourceId``.
        """
        return loadDiaSourcesFromApdb(self.apdb, self._paddedRegion(region),
                                      diaObjects.loc[:, "diaObjectId"], visitTime, self.schema, self.log)

    @timeMethod
    def loadRefreshedDiaForcedSources(self, region, diaObjects, visitTime):
        """Reload the DiaForcedSource history from the Apdb.

        Used only in non-time-critical environments where it is more important
        to load the most recent DiaForcedSources than to save time by preloading
        catalogs.

        Parameters
        ----------
        region : `sphgeom.Region`
            Region containing the current exposure to load the history from
            the APDB.
        diaObjects : `pandas.DataFrame`
            DiaObjects to load the history for, indexed by ``diaObjectId``.
        visitTime : `astropy.time.Time`
            Time of the current visit.

        Returns
        -------
        diaForcedSources : `pandas.DataFrame`
            DiaForcedSource history loaded from the Apdb, indexed by
            ``diaObjectId`` and ``diaForcedSourceId``.
        """
        return loadDiaForcedSourcesFromApdb(self.apdb, self._paddedRegion(region),
                                            diaObjects.loc[:, "diaObjectId"], visitTime, self.schema,
                                            self.log)

    def _paddedRegion(self, region):
        """Pad a region by the configured margin.

        Parameters
        ----------
        region : `sphgeom.Region`
            Region containing the current exposure.

        Returns
        -------
        region : `sphgeom.Region`
            The region, expanded by ``config.angleMargin``.
        """
        return paddedRegion(region, lsst.sphgeom.Angle.fromDegrees(self.config.angleMargin/3600.))

    @timeMethod
    def writeToApdb(self, updatedDiaObjects, associatedDiaSources, diaForcedSources):
        """Write to the Alert Production Database (Apdb).

        Store DiaSources, updated DiaObjects, and DiaForcedSources in the
        Alert Production Database (Apdb).

        Parameters
        ----------
        updatedDiaObjects : `pandas.DataFrame`
            Catalog of updated DiaObjects.
        associatedDiaSources : `pandas.DataFrame`
            Associated DiaSources with DiaObjects.
        diaForcedSources : `pandas.DataFrame`
            Catalog of calibrated forced photometered fluxes on both the
            difference and direct images at DiaObject locations.

        Returns
        -------
        validityStart : `lsst.daf.base.DateTime`
            Time at which the APDB was updated.
        """
        # Store DiaSources, updated DiaObjects, and DiaForcedSources in the
        # Apdb.
        # Drop empty columns that are nullable in the APDB.
        diaObjectStore = dropEmptyColumns(self.schema, updatedDiaObjects, tableName="DiaObject")
        diaSourceStore = dropEmptyColumns(self.schema, associatedDiaSources, tableName="DiaSource")
        diaForcedSourceStore = dropEmptyColumns(self.schema, diaForcedSources, tableName="DiaForcedSource")

        validityStart = DateTime.now()
        self.apdb.store(
            validityStart.toAstropy(),
            diaObjectStore,
            diaSourceStore,
            diaForcedSourceStore)
        self.log.info("APDB updated.")

        return validityStart

    def testDataFrameIndex(self, df):
        """Test the sorted DataFrame index for duplicates.

        Wrapped as a separate function to allow for mocking of the this task
        in unittesting. Default of a mock return for this test is True.

        Parameters
        ----------
        df : `pandas.DataFrame`
            DataFrame to text.

        Returns
        -------
        `bool`
            True if DataFrame contains duplicate rows.
        """
        return df.index.has_duplicates

    def _add_association_meta_data(self,
                                   nUpdatedDiaObjects,
                                   nUnassociatedDiaObjects,
                                   nNewDiaObjects,
                                   nTotalSsObjects,
                                   nAssociatedSsObjects):
        """Store summaries of the association step in the task metadata.

        Parameters
        ----------
        nUpdatedDiaObjects : `int`
            Number of previous DiaObjects associated and updated in this
            ccdVisit.
        nUnassociatedDiaObjects : `int`
            Number of previous DiaObjects that were not associated or updated
            in this ccdVisit.
        nNewDiaObjects : `int`
            Number of newly created DiaObjects for this ccdVisit.
        nTotalSsObjects : `int`
            Number of SolarSystemObjects within the observable detector
            area.
        nAssociatedSsObjects : `int`
            Number of successfully associated SolarSystemObjects.
        """
        self.metadata['numUpdatedDiaObjects'] = nUpdatedDiaObjects
        self.metadata['numUnassociatedDiaObjects'] = nUnassociatedDiaObjects
        self.metadata['numNewDiaObjects'] = nNewDiaObjects
        self.metadata['numTotalSolarSystemObjects'] = nTotalSsObjects
        self.metadata['numAssociatedSsObjects'] = nAssociatedSsObjects

    def purgeDiaObjects(self, bbox, wcs, diaObjCat, diaObjectIds=None, buffer=0):
        """Drop diaObjects that are outside the exposure bounding box.

        Parameters
        ----------
        bbox : `lsst.geom.Box2I`
            Bounding box of the exposure.
        wcs : `lsst.afw.geom.SkyWcs`
            Coordinate system definition (wcs) for the exposure.
        diaObjCat : `pandas.DataFrame`
            DiaObjects loaded from the Apdb.
        buffer : `int`, optional
            Width, in pixels, to pad the exposure bounding box.

        Returns
        -------
        diaObjCat : `pandas.DataFrame`
            DiaObjects loaded from the Apdb, restricted to the exposure
            bounding box.
        """
        # Copy the bbox so the caller's box is not mutated by grow().
        bbox = type(bbox)(bbox)
        try:
            bbox.grow(buffer)
            raVals = diaObjCat.ra.to_numpy()
            decVals = diaObjCat.dec.to_numpy()
            xVals, yVals = wcs.skyToPixelArray(raVals, decVals, degrees=True)
            selector = bbox.contains(xVals, yVals)
            nPurged = np.sum(~selector)
            if nPurged > 0:
                if diaObjectIds is not None:
                    # We also need to drop any of the associated IDs if this runs after association
                    purgedIds = diaObjCat[~selector].diaObjectId
                    diaObjectIds = diaObjectIds[~np.isin(diaObjectIds, purgedIds)]
                    self.log.info("Dropped %i diaObjects that were outside the bbox "
                                  "after association, leaving %i in the catalog",
                                  nPurged, len(diaObjCat) - nPurged)
                else:
                    self.log.info("Dropped %i diaObjects that were outside the padded bbox "
                                  "before association, leaving %i in the catalog",
                                  nPurged, len(diaObjCat) - nPurged)
                diaObjCat = diaObjCat[selector].copy()
        except (AttributeError, KeyError, ValueError) as e:
            self.log.warning("Error attempting to check diaObject history: %s", e, exc_info=e)
        return diaObjCat, diaObjectIds

    def mergeCatalogs(self, originalCatalog, newCatalog, tableName):
        """Combine two catalogs, ensuring that the new catalog conforms to the schema.

        Parameters
        ----------
        originalCatalog : `pandas.DataFrame`
            The original catalog to be added to.
        newCatalog : `pandas.DataFrame`
            The new catalog to append to `originalCatalog`
        tableName : `str`
            Name of the table in the schema to use.

        Returns
        -------
        mergedCatalog : `pandas.DataFrame`
            The combined catalog, with all of the rows from ``originalCatalog``
            ordered before the rows of ``newCatalog``
        """
        if len(newCatalog) > 0:
            catalog = convertDataFrameToSdmSchema(self.schema, newCatalog,
                                                  tableName=tableName, skipIndex=True)

            mergedCatalog = pd.concat([originalCatalog, catalog], sort=True)
        else:
            mergedCatalog = pd.concat([originalCatalog], sort=True)
        return mergedCatalog.loc[:, originalCatalog.columns]

    def updateObjectTable(self, diaObjects, diaSources):
        """Update the diaObject table with the new diaSource records.

        Parameters
        ----------
        diaObjects : `pandas.DataFrame`
            Table of new DiaObjects merged with their history.
        diaSources : `pandas.DataFrame`
            The combined preloaded and associated diaSource catalog.

        Returns
        -------
        updatedDiaObjects : `pandas.DataFrame`
            Table of DiaObjects updated with the number of associated DiaSources
        """
        # Group on the index level explicitly since diaObjectId is both an
        # index and a (duplicated) column
        nDiaSources = diaSources.groupby(level="diaObjectId").size().rename("nDiaSources")
        diaObjects = diaObjects.drop(columns="nDiaSources", errors="ignore")
        updatedDiaObjects = diaObjects.join(nDiaSources, how="left")
        return updatedDiaObjects

    @staticmethod
    def checkTableIndex(dataFrame, index):
        if dataFrame.index.name is None:
            # The expected index may or may not be set, depending on whether
            # the table was written originally as a DataFrame or something else
            # Parquet-friendly.
            dataFrame.set_index(index, drop=False, inplace=True)
