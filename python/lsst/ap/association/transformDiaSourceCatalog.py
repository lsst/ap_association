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

__all__ = ("TransformDiaSourceCatalogConnections",
           "TransformDiaSourceCatalogConfig",
           "TransformDiaSourceCatalogTask",
           "UnpackApdbFlags")

import dataclasses
import os
import yaml

import numpy as np

from lsst.resources import ResourcePath
from lsst.daf.base import DateTime
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.pipe.base.connectionTypes as connTypes
from lsst.pipe.tasks.postprocess import TransformCatalogBaseTask, TransformCatalogBaseConfig
from lsst.pipe.tasks.functors import Column
from lsst.utils.timer import timeMethod

from lsst.pipe.tasks.schemaUtils import convertDataFrameToSdmSchema, readSdmSchemaFile

from .utils import getAcceptedTrails

_UNKNOWN_INSTRUMENT = "UNKNOWN"
"""Name of the template instrument when it is not known, as recorded by
`lsst.images.DifferenceImageTemplateInfo`.
"""


class TransformDiaSourceCatalogConnections(pipeBase.PipelineTaskConnections,
                                           dimensions=("instrument", "visit", "detector"),
                                           defaultTemplates={"coaddName": "deep", "fakesType": ""}):
    diaSourceSchema = connTypes.InitInput(
        doc="Schema for DIASource catalog output by ImageDifference.",
        storageClass="SourceCatalog",
        name="{fakesType}{coaddName}Diff_diaSrc_schema",
    )
    diaSourceCat = connTypes.Input(
        doc="Catalog of DiaSources produced during image differencing.",
        name="{fakesType}{coaddName}Diff_candidateDiaSrc",
        storageClass="SourceCatalog",
        dimensions=("instrument", "visit", "detector"),
    )
    diffIm = connTypes.Input(
        doc="Difference image on which the DiaSources were detected.",
        name="{fakesType}{coaddName}Diff_differenceExp",
        storageClass="ExposureF",
        dimensions=("instrument", "visit", "detector"),
    )
    diaSourceTable = connTypes.Output(
        doc=".",
        name="{fakesType}{coaddName}Diff_diaSrcTable",
        storageClass="ArrowAstropy",
        dimensions=("instrument", "visit", "detector"),
    )

    def __init__(self, *, config=None):
        super().__init__(config=config)
        if config.input_image_type == "future":
            self.diffIm = dataclasses.replace(self.diffIm, storageClass="DifferenceImage")


class TransformDiaSourceCatalogConfig(TransformCatalogBaseConfig,
                                      pipelineConnections=TransformDiaSourceCatalogConnections):
    input_image_type = pexConfig.ChoiceField[str](
        doc="Type of the input difference image. run() takes an"
            " lsst.afw.image.Exposure either way.",
        allowed={
            "legacy": "Read an `lsst.afw.image.Exposure`.",
            "future": "Read an `lsst.images.DifferenceImage`.",
        },
        optional=False,
        default="legacy",
    )
    flagMap = pexConfig.Field(
        dtype=str,
        doc="Yaml file specifying SciencePipelines flag fields to bit packs.",
        default=os.path.join("${AP_ASSOCIATION_DIR}",
                             "data",
                             "association-flag-map.yaml"),
    )
    flagRenameMap = pexConfig.Field(
        dtype=str,
        doc="Yaml file specifying specifying rules to rename flag names",
        default=os.path.join("${AP_ASSOCIATION_DIR}",
                             "data",
                             "flag-rename-rules.yaml"),
    )
    doRemoveSkySources = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Input DiaSource catalog contains SkySources that should be "
            "removed before storing the output DiaSource catalog.",
    )
    # TODO: remove on DM-41532
    doPackFlags = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Do pack the flags into one integer column named 'flags'."
            "If False, instead produce one boolean column per flag.",
        deprecated="This field is no longer used. Will be removed after v28."
    )
    doUseApdbSchema = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Use the APDB schema to coerce the data types of the output columns.",
        deprecated="This field has been renamed to doUseSchema, and will be "
        "removed after v30."
    )
    doUseSchema = pexConfig.Field(
        dtype=bool,
        default=False,
        doc="Use an existing schema to coerce the data types of the output columns."
    )
    schemaDir = pexConfig.Field(
        dtype=str,
        doc="Path to the directory containing schema definitions.",
        default=os.path.join("${SDM_SCHEMAS_DIR}",
                             "yml"),
    )
    schemaFile = pexConfig.Field(
        dtype=str,
        doc="Yaml file specifying the schema of the output catalog.",
        default="apdb.yaml",
    )
    schemaName = pexConfig.Field(
        dtype=str,
        doc="Name of the table in the schema file to read.",
        default="ApdbSchema",
        deprecated="This config is no longer used, and will be removed after v30"
    )

    def setDefaults(self):
        super().setDefaults()
        self.functorFile = os.path.join("${AP_ASSOCIATION_DIR}",
                                        "data",
                                        "DiaSource.yaml")


class TransformDiaSourceCatalogTask(TransformCatalogBaseTask):
    """Transform a DiaSource catalog by calibrating and renaming columns to
    produce a table ready to insert into the Apdb.

    Parameters
    ----------
    initInputs : `dict`
        Must contain ``diaSourceSchema`` as the schema for the input catalog.
    """
    ConfigClass = TransformDiaSourceCatalogConfig
    _DefaultName = "transformDiaSourceCatalog"
    # Needed to create a valid TransformCatalogBaseTask, but unused
    inputDataset = "deepDiff_diaSrc"
    outputDataset = "deepDiff_diaSrcTable"

    def __init__(self, initInputs, **kwargs):
        super().__init__(**kwargs)
        self.funcs = self.getFunctors()
        self.inputSchema = initInputs['diaSourceSchema'].schema
        self._create_bit_pack_mappings()
        if self.config.doUseSchema:
            schemaFile = os.path.join(self.config.schemaDir, self.config.schemaFile)
            self.schema = readSdmSchemaFile(schemaFile)
        else:
            self.schema = None

        if not self.config.doPackFlags:
            # get the flag rename rules
            with open(os.path.expandvars(self.config.flagRenameMap)) as yaml_stream:
                self.rename_rules = list(yaml.safe_load_all(yaml_stream))

    def _create_bit_pack_mappings(self):
        """Setup all flag bit packings.
        """
        self.bit_pack_columns = []
        flag_map_file = os.path.expandvars(self.config.flagMap)
        with open(flag_map_file) as yaml_stream:
            table_list = list(yaml.safe_load_all(yaml_stream))
            for table in table_list:
                if table['tableName'] == 'DiaSource':
                    self.bit_pack_columns = table['columns']
                    break

        # Test that all flags requested are present in the input schemas.
        # Output schemas are flexible, however if names are not specified in
        # the Apdb schema, flag columns will not be persisted.
        for outputFlag in self.bit_pack_columns:
            bitList = outputFlag['bitList']
            for bit in bitList:
                try:
                    self.inputSchema.find(bit['name'])
                except KeyError:
                    raise KeyError(
                        "Requested column %s not found in input DiaSource "
                        "schema. Please check that the requested input "
                        "column exists." % bit['name'])

    def runQuantum(self, butlerQC, inputRefs, outputRefs):
        inputs = butlerQC.get(inputRefs)
        inputs["band"] = butlerQC.quantum.dataId["band"]
        inputs["instrument"] = butlerQC.quantum.dataId["instrument"]
        if self.config.input_image_type == "future":
            # Templates are required to all use the same instrument.
            templates = getattr(inputs["diffIm"], "templates", None)
            if templates:
                inputs["templateInstrument"] = templates[0].instrument
            inputs["diffIm"] = inputs["diffIm"].to_legacy()

        outputs = self.run(**inputs)

        butlerQC.put(outputs, outputRefs)

    @timeMethod
    def run(self,
            diaSourceCat,
            diffIm,
            band,
            reliability=None,
            instrument=None,
            templateInstrument=None):
        """Convert input catalog to ParquetTable/Pandas and run functors.

        Additionally, add new columns for stripping information from the
        exposure and into the DiaSource catalog.

        Parameters
        ----------
        diaSourceCat : `lsst.afw.table.SourceCatalog`
            Catalog of sources measured on the difference image.
        diffIm : `lsst.afw.image.Exposure`
            Result of subtracting template and science images.
        band : `str`
            Filter band of the science image.
        reliability : `lsst.afw.table.SourceCatalog`
            Reliability (e.g. real/bogus) scores, row-matched to
            ``diaSourceCat``.
        instrument : `str`, optional
            Name of the instrument that took the science image.
        templateInstrument : `str`, optional
            Name of the instrument recorded for the template, or `None` if it
            is not known.

        Returns
        -------
        results : `lsst.pipe.base.Struct`
            Results struct with components.

            - ``diaSourceTable`` : Catalog of DiaSources with calibrated values
              and renamed columns.
              (`lsst.pipe.tasks.ParquetTable` or `pandas.DataFrame`)
        """
        self.log.info(
            "Transforming/standardizing the DiaSource table for visit,detector: %i, %i",
            diffIm.visitInfo.id, diffIm.detector.getId())

        diaSourceDf = diaSourceCat.asAstropy().to_pandas()
        if self.config.doRemoveSkySources:
            diaSourceDf = diaSourceDf[~diaSourceDf["sky_source"]]
            diaSourceCat = diaSourceCat[~diaSourceCat["sky_source"]]

        # Need UTC time but without a timezone because pandas requires a
        # naive datetime.
        diaSourceDf["timeProcessedMjdTai"] = DateTime.now().get(system=DateTime.MJD, scale=DateTime.TAI)
        diaSourceDf["snr"] = getSignificance(diaSourceCat)
        diaSourceDf["bboxSize"] = self.computeBBoxSizes(diaSourceCat)
        diaSourceDf["visit"] = diffIm.visitInfo.id
        # int16 instead of uint8 because databases don't like unsigned bytes.
        diaSourceDf["detector"] = np.int16(diffIm.detector.getId())
        diaSourceDf["band"] = band
        diaSourceDf["midpointMjdTai"] = diffIm.visitInfo.date.get(system=DateTime.MJD)
        diaSourceDf["exposureTime"] = diffIm.visitInfo.exposureTime
        diaSourceDf["diaObjectId"] = 0
        diaSourceDf["ssObjectId"] = 0
        templateInstrument = templateInstrument or _UNKNOWN_INSTRUMENT
        mixedInstruments = (instrument is not None
                            and templateInstrument not in (_UNKNOWN_INSTRUMENT, instrument))
        diaSourceDf["templateInstrument"] = templateInstrument
        diaSourceDf["mixedInstruments"] = mixedInstruments
        # Only templates from another instrument have a nonzero version for now.
        diaSourceDf["templateVersion"] = 1 if mixedInstruments else 0

        # TODO: this has been formally deprecated and should be removed too
        if self.config.doPackFlags:
            # either bitpack the flags
            self.bitPackFlags(diaSourceDf)
        else:
            # or add the individual flag functors
            self.addUnpackedFlagFunctors()
            # and remove the packed flag functor
            if 'flags' in self.funcs.funcDict:
                del self.funcs.funcDict['flags']

        df = self.transform(band,
                            diaSourceDf,
                            self.funcs,
                            dataId=None).df
        if "trailAlgorithm" in df.columns:
            applyTrailMeasurements(df, diaSourceDf)
        if self.config.doUseSchema:
            df = convertDataFrameToSdmSchema(self.schema, df, tableName="DiaSource")

        return pipeBase.Struct(
            diaSourceTable=df,
        )

    def addUnpackedFlagFunctors(self):
        """Add Column functor for each of the flags to the internal functor
        dictionary.
        """
        for flag in self.bit_pack_columns[0]['bitList']:
            flagName = flag['name']
            targetName = self.funcs.renameCol(flagName, self.rename_rules[0]['flag_rename_rules'])
            self.funcs.update({targetName: Column(flagName)})

    def computeBBoxSizes(self, inputCatalog):
        """Compute the size of a square bbox that fully contains the detection
        footprint.

        Parameters
        ----------
        inputCatalog : `lsst.afw.table.SourceCatalog`
            Catalog containing detected footprints.

        Returns
        -------
        outputBBoxSizes : `np.ndarray`, (N,)
            Array of bbox sizes.
        """
        # Schema validation requires that this field is int.
        outputBBoxSizes = np.empty(len(inputCatalog), dtype=int)
        for i, record in enumerate(inputCatalog):
            footprintBBox = record.getFootprint().getBBox()
            # Compute twice the size of the largest dimension of the footprint
            # bounding box. This is the largest footprint we should need to cover
            # the complete DiaSource assuming the centroid is within the bounding
            # box.
            maxSize = 2 * np.max([footprintBBox.getWidth(),
                                  footprintBBox.getHeight()])
            recX = record.getCentroid().x
            recY = record.getCentroid().y
            bboxSize = int(
                np.ceil(2 * np.max(np.fabs([footprintBBox.maxX - recX,
                                            footprintBBox.minX - recX,
                                            footprintBBox.maxY - recY,
                                            footprintBBox.minY - recY]))))
            if bboxSize > maxSize:
                bboxSize = maxSize
            outputBBoxSizes[i] = bboxSize

        return outputBBoxSizes

    def bitPackFlags(self, df):
        """Pack requested flag columns in inputRecord into single columns in
        outputRecord.

        Parameters
        ----------
        df : `pandas.DataFrame`
            DataFrame to read bits from and pack them into.
        """
        for outputFlag in self.bit_pack_columns:
            bitList = outputFlag['bitList']
            value = np.zeros(len(df), dtype=np.uint64)
            for bit in bitList:
                # Hard type the bit arrays.
                value += (df[bit['name']]*2**bit['bit']).to_numpy().astype(np.uint64)
            df[outputFlag['columnName']] = value


_TRAIL_VALUE_COLUMNS = ("trailFlux", "trailFluxErr", "trailRa", "trailRaErr", "trailDec", "trailDecErr",
                        "trailLength", "trailLengthErr", "trailAngle", "trailAngleErr", "trailChi2")
"""DiaSource trail columns that are NULL unless the trail fit is accepted.
"""

# DiaSource position columns and the Veres fields that replace them; both
# use the same units.
_TRAIL_POSITION_COLUMNS = (
    ("x", "centroid_x"),
    ("y", "centroid_y"),
    ("xErr", "centroid_xErr"),
    ("yErr", "centroid_yErr"),
    ("ra", "ra"),
    ("dec", "dec"),
    ("raErr", "raErr"),
    ("decErr", "decErr"),
    ("ra_dec_Cov", "ra_dec_Cov"),
)


def applyTrailMeasurements(df, diaSourceDf):
    """Remove the trail values of fits that are not accepted, and use the
    trail position of accepted fits.

    Parameters
    ----------
    df : `pandas.DataFrame`
        Standardized DiaSources, modified in place.
    diaSourceDf : `pandas.DataFrame`
        Measured sources that ``df`` was computed from, row-matched to it.

    Notes
    -----
    ``trailAlgorithm`` and ``trail_flag`` come from the Veres plugin's
    ``algorithmKey`` and ``flag_algorithm``. The trail values and
    ``trail_flag_edge`` are kept only for accepted fits; ``trailNdata`` is 0
    otherwise.
    """
    if len(df) != len(diaSourceDf):
        raise RuntimeError(f"{len(df)} DiaSources but {len(diaSourceDf)} measured sources.")
    accepted = getAcceptedTrails(diaSourceDf)
    veres = "ext_trailedSources_Veres_"
    if "trail_flag_edge" in df.columns:
        df["trail_flag_edge"] = accepted & df["trail_flag_edge"].to_numpy(dtype=bool)
    if "trailNdata" in df.columns:
        df["trailNdata"] = np.where(accepted, df["trailNdata"].to_numpy(), 0)
    for column in _TRAIL_VALUE_COLUMNS:
        if column in df.columns:
            df[column] = np.where(accepted, df[column].to_numpy(dtype=float), np.nan)
    for column, field in _TRAIL_POSITION_COLUMNS:
        if column in df.columns:
            df[column] = np.where(accepted, diaSourceDf[veres + field].to_numpy(), df[column].to_numpy())


class UnpackApdbFlags:
    """Class for unpacking bits from integer flag fields stored in the Apdb.

    Attributes
    ----------
    flag_map_file : `lsst.resources.ResourcePathExpression`
        Absolute or relative URI to a yaml file specifiying mappings of flags
        to integer bits.
    table_name : `str`
        Name of the Apdb table the integer bit data are coming from.
    """

    def __init__(self, flag_map_file, table_name):
        self.bit_pack_columns = []
        flag_map_file = os.path.expandvars(flag_map_file)
        with ResourcePath(flag_map_file, forceDirectory=False).open("r") as yaml_stream:
            table_list = list(yaml.safe_load_all(yaml_stream))
            for table in table_list:
                if table['tableName'] == table_name:
                    self.bit_pack_columns = table['columns']
                    break

        self.output_flag_columns = {}

        for column in self.bit_pack_columns:
            names = {}
            for bit in column["bitList"]:
                names[bit["name"]] = bit["bit"]
            self.output_flag_columns[column["columnName"]] = names

    def unpack(self, input_flag_values, flag_name):
        """Determine individual boolean flags from an input array of unsigned
        ints.

        Parameters
        ----------
        input_flag_values : array-like of type uint
            Array of integer packed bit flags to unpack.
        flag_name : `str`
            Apdb column name from the loaded file, e.g. "flags".

        Returns
        -------
        output_flags : `numpy.ndarray`
            Numpy structured array of booleans, one column per flag in the
            loaded file.
        """
        output_flags = np.zeros(len(input_flag_values),
                                dtype=[(name, bool) for name in self.output_flag_columns[flag_name]])

        for name in self.output_flag_columns[flag_name]:
            masked_bits = np.bitwise_and(input_flag_values,
                                         2**self.output_flag_columns[flag_name][name])
            output_flags[name] = masked_bits

        return output_flags

    def flagExists(self, flagName, columnName='flags'):
        """Check if named flag is in the bitpacked flag set.

        Parameters:
        ----------
        flagName : `str`
            Flag name to search for.
        columnName : `str`, optional
            Name of bitpacked flag column to search in.

        Returns
        -------
        flagExists : `bool`
            `True` if `flagName` is present in `columnName`.

        Raises
        ------
        ValueError
            Raised if `columnName` is not defined.
        """
        if columnName not in self.output_flag_columns:
            raise ValueError(f'column {columnName} not in flag map: {self.output_flag_columns}')

        return flagName in [c for c in self.output_flag_columns[columnName]]

    def makeFlagBitMask(self, flagNames, columnName='flags'):
        """Return a bitmask corresponding to the supplied flag names.

        Parameters:
        ----------
        flagNames : `list` [`str`]
            Flag names to include in the bitmask.
        columnName : `str`, optional
            Name of bitpacked flag column.

        Returns
        -------
        bitmask : `np.unit64`
            Bitmask corresponding to the supplied flag names given the loaded configuration.

        Raises
        ------
        ValueError
            Raised if a flag in `flagName` is not included in `columnName`.
        """
        bitmask = np.uint64(0)

        for flag in flagNames:
            if not self.flagExists(flag, columnName=columnName):
                raise ValueError(f"flag '{flag}' not included in '{columnName}' flag column")

        for outputFlag in self.bit_pack_columns:
            if outputFlag['columnName'] == columnName:
                bitList = outputFlag['bitList']
                for bit in bitList:
                    if bit['name'] in flagNames:
                        bitmask += np.uint64(2**bit['bit'])

        return bitmask


def getSignificance(catalog):
    """Return the significance value of the first peak in each source
    footprint, or NaN for peaks without a significance field.

    Parameters
    ----------
    catalog : `lsst.afw.table.SourceCatalog`
        Catalog to process.

    Returns
    -------
    significance : `np.ndarray`, (N,)
        Signficance of the first peak in each source footprint.
    """
    result = np.full(len(catalog), np.nan)
    for i, record in enumerate(catalog):
        peaks = record.getFootprint().peaks
        if "significance" in peaks.schema:
            result[i] = peaks[0]["significance"]
    return result
