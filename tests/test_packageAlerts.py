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

import datetime
from decimal import Decimal
import io
import os

import numpy as np
import pandas as pd
import tempfile
import unittest
from unittest.mock import patch, Mock
from astropy import wcs
from astropy.nddata import CCDData
import fastavro
try:
    import confluent_kafka
    from confluent_kafka import KafkaException
except ImportError:
    confluent_kafka = None

import lsst.alert.packet as alertPack
from lsst.ap.association import PackageAlertsConfig, PackageAlertsTask
from lsst.ap.association.packageAlerts import _toAlertValues
from lsst.ap.association.utils import readMpcOrbitsSchema, readSchemaFromApdb
from lsst.afw.cameraGeom.testUtils import DetectorWrapper
import lsst.afw.image as afwImage
from lsst.daf.base import DateTime
from lsst.dax.apdb import Apdb, ApdbSql
import lsst.geom as geom
import lsst.meas.base.tests
from lsst.sphgeom import Box
import lsst.utils.tests
from lsst.pipe.tasks.functors import LocalWcs
from lsst.pipe.tasks.schemaUtils import convertDataFrameToSdmSchema
import utils_tests


def _roundTripThroughApdb(objects, sources, forcedSources, dateTime):
    """Run object and source catalogs through the Apdb to get the correct
    table schemas.

    Parameters
    ----------
    objects : `pandas.DataFrame`
        Set of test DiaObjects to round trip.
    sources : `pandas.DataFrame`
        Set of test DiaSources to round trip.
    forcedSources : `pandas.DataFrame`
        Set of test DiaForcedSources to round trip.
    dateTime : `astropy.time.Time`
        Time for the Apdb.

    Returns
    -------
    objects : `pandas.DataFrame`
        Round tripped objects.
    sources : `pandas.DataFrame`
        Round tripped sources.
    """
    with tempfile.NamedTemporaryFile() as tmpFile:
        apdbConfig = ApdbSql.init_database(db_url="sqlite:///" + tmpFile.name)
        apdb = Apdb.from_config(apdbConfig)

        wholeSky = Box.full()
        loadedObjects = apdb.getDiaObjects(wholeSky)
        if loadedObjects.empty:
            diaObjects = objects
        else:
            diaObjects = pd.concat([loadedObjects, objects])
        loadedDiaSources = apdb.getDiaSources(wholeSky, [], dateTime)
        if loadedDiaSources.empty:
            diaSources = sources
        else:
            diaSources = pd.concat([loadedDiaSources, sources])
        loadedDiaForcedSources = apdb.getDiaForcedSources(wholeSky, [], dateTime)
        if loadedDiaForcedSources.empty:
            diaForcedSources = forcedSources
        else:
            diaForcedSources = pd.concat([loadedDiaForcedSources, forcedSources])

        apdb.store(dateTime, diaObjects, diaSources, diaForcedSources)

        diaObjects = apdb.getDiaObjects(wholeSky)
        diaSources = apdb.getDiaSources(wholeSky,
                                        np.unique(diaObjects["diaObjectId"]),
                                        dateTime)
        diaForcedSources = apdb.getDiaForcedSources(
            wholeSky, np.unique(diaObjects["diaObjectId"]), dateTime)

    diaObjects.set_index("diaObjectId", drop=False, inplace=True)
    diaSources.set_index(["diaObjectId", "band", "diaSourceId"],
                         drop=False,
                         inplace=True)
    diaForcedSources.set_index(["diaObjectId"], drop=False, inplace=True)

    # apply SDM type standardization to catch pandas typing issues
    schema = readSchemaFromApdb(apdb)
    diaObjects = convertDataFrameToSdmSchema(schema, diaObjects, tableName="DiaObject", skipIndex=True)
    diaSources = convertDataFrameToSdmSchema(schema, diaSources, tableName="DiaSource", skipIndex=True)
    diaForcedSources = convertDataFrameToSdmSchema(schema, diaForcedSources, tableName="DiaForcedSource",
                                                   skipIndex=True)

    return (diaObjects, diaSources, diaForcedSources)


def _makeApdbSchema():
    """Return the table schemas of a new APDB, as DiaPipelineTask builds
    them.
    """
    with tempfile.NamedTemporaryFile() as tmpFile:
        apdb = Apdb.from_config(ApdbSql.init_database(db_url="sqlite:///" + tmpFile.name))
        schema = readSchemaFromApdb(apdb)
        schema["mpc_orbits"] = readMpcOrbitsSchema(apdb)
        return schema


VISIT = 2
DETECTOR = 42


def mock_alert(dia_source_id):
    """Generate a minimal mock alert.
    """
    return {
        "diaSourceId": dia_source_id,
        "diaSource": {
            "midpointMjdTai": 5,
            "diaSourceId": 1234,
            "visit": VISIT,
            "detector": DETECTOR,
            "band": 'g',
            "ra": 12.5,
            "dec": -16.9,
            # These types are 32-bit floats in the avro schema, so we have to
            # make them that type here, so that they round trip appropriately.
            "x": np.float32(15.7),
            "y": np.float32(89.8),
            "apFlux": np.float32(54.85),
            "apFluxErr": np.float32(70.0),
            "snr": np.float32(6.7),
            "psfFlux": np.float32(700.0),
            "psfFluxErr": np.float32(90.0),
            "psfNdata": int(25),
            "dipoleNdata": int(43),
            "trailNdata": int(5),
            "bboxSize": int(50),
            "templateInstrument": "TESTCam",
            "templateVersion": 0,
            "mixedInstruments": False,
            # unlike in transformDiaSourceCatalog.py we need a timezone-aware
            # version because mock_alert does not go through pandas
            "timeProcessedMjdTai": DateTime.now().get(system=DateTime.MJD, scale=DateTime.TAI)
        }
    }


def mock_ss_alert(dia_source_id, ss_object_id):
    """Generate a minimal mock alert.
    """
    alert = mock_alert(dia_source_id)
    alert['mpc_orbits'] = {
        'id': 42,
        'designation': '2020 AH11',  # a string-typed field
        'q': np.float64(0.99999),  # a double-typed field
        'unpacked_primary_provisional_designation': '2020 AH11',
        'packed_primary_provisional_designation': 'J201AH1',

    }
    alert['ssSource'] = {
        'diaSourceId': dia_source_id,
        'ssObjectId': ss_object_id,
        'eclLambda': np.float64(3.141592),  # a double-typed field
        'eclBeta': np.float64(3.141592),  # a double-typed field
        'galLon': np.float64(3.141592),  # a double-typed field
        'galLat': np.float64(3.141592),  # a double-typed field
        'helioRange': np.float32(3.141592),  # a float-typed field
    }
    return alert


def _deserialize_alert(alert_bytes):
    """Deserialize an alert message from Kafka.

    Parameters
    ----------
    alert_bytes : `bytes`
        Binary-encoding serialized Avro alert, including Confluent Wire
        Format prefix.

    Returns
    -------
    alert : `dict`
        An alert payload.
    """
    schema = alertPack.Schema.from_uri(str(alertPack.get_uri_to_latest_schema()))
    content_bytes = io.BytesIO(alert_bytes[5:])

    return fastavro.schemaless_reader(content_bytes, schema.definition)


class TestPackageAlerts(lsst.utils.tests.TestCase):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.apdbSchema = _makeApdbSchema()

    def setUp(self):
        # Create an instance of random generator with fixed seed.
        rng = np.random.default_rng(1234)

        patcher = patch.dict(os.environ, {"AP_KAFKA_PRODUCER_PASSWORD": "fake_password",
                                          "AP_KAFKA_PRODUCER_USERNAME": "fake_username",
                                          "AP_KAFKA_SERVER": "fake_server",
                                          "AP_KAFKA_TOPIC": "fake_topic"})
        self.environ = patcher.start()
        self.addCleanup(patcher.stop)
        self.cutoutSize = 35
        self.center = lsst.geom.Point2D(50.1, 49.8)
        self.bbox = lsst.geom.Box2I(lsst.geom.Point2I(-20, -30),
                                    lsst.geom.Extent2I(140, 160))
        self.dataset = lsst.meas.base.tests.TestDataset(self.bbox)
        self.dataset.addSource(100000.0, self.center)
        exposure, catalog = self.dataset.realize(
            10.0,
            self.dataset.makeMinimalSchema(),
            randomSeed=1234)
        self.exposure = exposure
        detector = DetectorWrapper(id=DETECTOR, bbox=exposure.getBBox()).detector
        self.exposure.setDetector(detector)

        visit = afwImage.VisitInfo(
            id=VISIT,
            exposureTime=200.,
            date=DateTime("2014-05-13T17:00:00.000000000",
                          DateTime.Timescale.TAI),
            boresightRotAngle=geom.Angle(0.785398))
        self.exposure.info.id = 1234
        self.exposure.info.setVisitInfo(visit)

        self.exposure.setFilter(
            afwImage.FilterLabel(band='g', physical="g.MP9401"))

        diaObjects = utils_tests.makeDiaObjects(2, self.exposure, rng)
        diaSourceHistory = utils_tests.makeDiaSources(
            10, diaObjects["diaObjectId"].to_numpy(), self.exposure, rng)
        diaForcedSources = utils_tests.makeDiaForcedSources(
            10, diaObjects["diaObjectId"].to_numpy(), self.exposure, rng)
        self.diaObjects, diaSourceHistory, self.diaForcedSources = _roundTripThroughApdb(
            diaObjects,
            diaSourceHistory,
            diaForcedSources,
            self.exposure.visitInfo.date.toAstropy())
        diaSourceHistory["programId"] = 0

        self.diaSources = diaSourceHistory.loc[[(1, "g", 9), (2, "g", 10)], :]
        self.diaSources["bboxSize"] = self.cutoutSize
        self.diaSourceHistory = diaSourceHistory.drop(labels=[(1, "g", 9),
                                                              (2, "g", 10)])

        self.cutoutWcs = wcs.WCS(naxis=2)
        self.cutoutWcs.wcs.crpix = [self.center[0], self.center[1]]
        self.cutoutWcs.wcs.crval = [
            self.exposure.getWcs().getSkyOrigin().getRa().asDegrees(),
            self.exposure.getWcs().getSkyOrigin().getDec().asDegrees()]
        self.cutoutWcs.wcs.cd = self.exposure.getWcs().getCdMatrix()
        self.cutoutWcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]

        # create a mask with planes=("BAD", "SATURATED", "EDGE")
        bad_bit = self.exposure.mask.getMaskPlane("BAD")
        self.exposure.mask.array[50:55, 100:110] |= bad_bit
        saturated_bit = self.exposure.mask.getMaskPlane("SAT")
        self.exposure.mask.array[10:25, 60:68] |= saturated_bit
        edge_bit = self.exposure.mask.getMaskPlane("EDGE")
        self.exposure.mask.array[0:5, ...] |= edge_bit

    def testCreateExtentMinimum(self):
        """Test the extent creation for the cutout bbox returns a cutout with
        the minimum cutouut size.
        """
        packConfig = PackageAlertsConfig()
        # Just create a minimum less than the default cutout size.
        packConfig.minCutoutSize = self.cutoutSize - 5
        packageAlerts = PackageAlertsTask(config=packConfig)
        extent = packageAlerts.createDiaSourceExtent(
            packConfig.minCutoutSize - 5)
        self.assertTrue(extent == geom.Extent2I(packConfig.minCutoutSize,
                                                packConfig.minCutoutSize))
        # Test that the cutout size is correctly increased.
        extent = packageAlerts.createDiaSourceExtent(self.cutoutSize)
        self.assertTrue(extent == geom.Extent2I(self.cutoutSize,
                                                self.cutoutSize))

    def testCreateExtentMaximum(self):
        """Test the extent creation for the cutout bbox returns a cutout with
        the maximum cutout size.
        """
        packConfig = PackageAlertsConfig()
        # Just create a maximum more than the default cutout size.
        packConfig.maxCutoutSize = self.cutoutSize + 5
        packageAlerts = PackageAlertsTask(config=packConfig)
        extent = packageAlerts.createDiaSourceExtent(
            packConfig.maxCutoutSize + 5)
        self.assertTrue(extent == geom.Extent2I(packConfig.maxCutoutSize,
                                                packConfig.maxCutoutSize))
        # Test that the cutout size is correctly reduced.
        extent = packageAlerts.createDiaSourceExtent(self.cutoutSize)
        self.assertTrue(extent == geom.Extent2I(self.cutoutSize,
                                                self.cutoutSize))

    def testPsfSerializedAsFloat32Bitpix(self):
        """Test that PSF is downcast to float32 and serialized with BITPIX=-32."""
        from astropy.io import fits

        packageAlerts = PackageAlertsTask()

        diaSrcId = 1234
        ccdData = packageAlerts.createCcdDataCutout(
            self.exposure,
            self.exposure.getWcs().getSkyOrigin(),
            self.exposure.getWcs().getPixelOrigin(),
            self.exposure.getBBox().getDimensions(),
            self.exposure.getPhotoCalib(),
            diaSrcId)

        self.assertIsNotNone(ccdData)
        self.assertIsNotNone(ccdData.psf)
        self.assertEqual(ccdData.psf.dtype, np.float32)

        cutoutBytes = packageAlerts.streamCcdDataToBytes(ccdData)

        with io.BytesIO(cutoutBytes) as bytesIO:
            with fits.open(bytesIO) as hdul:
                self.assertIn("PSFIMAGE", hdul)
                self.assertEqual(hdul["PSFIMAGE"].header["BITPIX"], -32)

        with io.BytesIO(cutoutBytes) as bytesIO:
            cutoutFromBytes = CCDData.read(bytesIO, format="fits")
        self.assertIsNotNone(cutoutFromBytes.psf)
        self.assertEqual(cutoutFromBytes.psf.dtype, '>f4')

    def testCreateCcdDataCutout(self):
        """Test that the data is being extracted into the CCDData cutout
        correctly.
        """
        packageAlerts = PackageAlertsTask()

        diaSrcId = 1234
        ccdData = packageAlerts.createCcdDataCutout(
            self.exposure,
            self.exposure.getWcs().getSkyOrigin(),
            self.exposure.getWcs().getPixelOrigin(),
            self.exposure.getBBox().getDimensions(),
            self.exposure.getPhotoCalib(),
            diaSrcId)
        calibExposure = self.exposure.getPhotoCalib().calibrateImage(
            self.exposure.getMaskedImage())

        self.assertFloatsAlmostEqual(ccdData.wcs.wcs.cd,
                                     self.cutoutWcs.wcs.cd)
        self.assertFloatsAlmostEqual(ccdData.data,
                                     calibExposure.getImage().array)
        self.assertFloatsAlmostEqual(
            ccdData.psf,
            self.exposure.psf.computeKernelImage(self.center).array.astype(np.float32),
            rtol=1e-6, atol=1e-6
        )
        self.assertFloatsAlmostEqual(self.exposure.mask.array, ccdData.flags)

        cutoutBytes = packageAlerts.streamCcdDataToBytes(ccdData)
        readCcdData = CCDData.read(io.BytesIO(cutoutBytes), format="fits", hdu_flags='MASKPLANE')
        self.assertFloatsAlmostEqual(self.exposure.mask.array, readCcdData.flags)
        self.assertFloatsAlmostEqual(readCcdData.data, ccdData.data)
        self.assertFloatsAlmostEqual(readCcdData.flags, ccdData.flags)

        # The WCS that readers find is that of the exposure at the center.
        self.assertTrue(readCcdData.wcs.has_celestial)
        self.assertEqual(readCcdData.wcs.wcs.radesys, "ICRS")
        origin = self.exposure.getWcs().getPixelOrigin()
        for offset in (geom.Extent2D(0, 0), geom.Extent2D(10, -5)):
            pixel = origin + offset
            ra, dec = readCcdData.wcs.pixel_to_world_values(
                pixel.x - self.exposure.getBBox().minX, pixel.y - self.exposure.getBBox().minY
            )
            separation = self.exposure.getWcs().pixelToSky(pixel).separation(
                geom.SpherePoint(float(ra), float(dec), geom.degrees)
            )
            self.assertLess(separation.asArcseconds(), 0.001)

        ccdData = packageAlerts.createCcdDataCutout(
            self.exposure,
            geom.SpherePoint(0, 0, geom.degrees),
            geom.Point2D(-100, -100),
            self.exposure.getBBox().getDimensions(),
            self.exposure.getPhotoCalib(),
            diaSrcId)
        self.assertTrue(ccdData is None)

    def testMakeLocalTransformMatrix(self):
        """Test that the local WCS approximation is correct.
        """
        packageAlerts = PackageAlertsTask()

        sphPoint = self.exposure.getWcs().pixelToSky(self.center)
        cutout = self.exposure.getCutout(sphPoint,
                                         geom.Extent2I(self.cutoutSize,
                                                       self.cutoutSize))
        cd = packageAlerts.makeLocalTransformMatrix(
            cutout.getWcs(), self.center, sphPoint)
        self.assertFloatsAlmostEqual(
            cd,
            cutout.getWcs().getCdMatrix(),
            rtol=5e-10,
            atol=5e-10)

    def testStreamCcdDataToBytes(self):
        """Test round tripping an CCDData cutout to bytes and back.
        """
        packageAlerts = PackageAlertsTask()

        sphPoint = self.exposure.getWcs().pixelToSky(self.center)
        cutout = self.exposure.getCutout(sphPoint,
                                         geom.Extent2I(self.cutoutSize,
                                                       self.cutoutSize))
        cutoutCcdData = CCDData(
            data=cutout.getImage().array,
            wcs=self.cutoutWcs,
            unit="adu")

        cutoutBytes = packageAlerts.streamCcdDataToBytes(cutoutCcdData)
        with io.BytesIO(cutoutBytes) as bytesIO:
            cutoutFromBytes = CCDData.read(bytesIO, format="fits")
        self.assertFloatsAlmostEqual(cutoutCcdData.data, cutoutFromBytes.data)

    def testFindMissingDiaSourceColumns(self):
        """Test that only the DiaSource columns that alerts require are
        reported missing.
        """
        packageAlerts = PackageAlertsTask()
        self.assertEqual(packageAlerts.findMissingDiaSourceColumns(self.diaSources), [])
        # templateMjdMean accepts null, so it may be absent.
        incomplete = self.diaSources.drop(columns=["mixedInstruments", "templateMjdMean", "templateVersion"])
        self.assertEqual(packageAlerts.findMissingDiaSourceColumns(incomplete),
                         ["templateVersion", "mixedInstruments"])

    def testMakeAlertDict(self):
        """Test stripping data from the various data products and into a
        dictionary "alert".
        """
        packageAlerts = PackageAlertsTask()
        dia_source_id = 1234

        for srcIdx, diaSource in self.diaSources.iterrows():
            sphPoint = geom.SpherePoint(diaSource["ra"],
                                        diaSource["dec"],
                                        geom.degrees)
            pixelPoint = geom.Point2D(diaSource["x"], diaSource["y"])
            cutout = self.exposure.getCutout(sphPoint,
                                             geom.Extent2I(self.cutoutSize,
                                                           self.cutoutSize))
            ccdCutout = packageAlerts.createCcdDataCutout(
                cutout,
                sphPoint,
                pixelPoint,
                geom.Extent2I(self.cutoutSize, self.cutoutSize),
                cutout.getPhotoCalib(),
                1234,
                rotPa=cutout.visitInfo.boresightRotAngle.asDegrees())
            cutoutBytes = packageAlerts.streamCcdDataToBytes(
                ccdCutout)
            objSources = self.diaSourceHistory.loc[srcIdx[0]]
            objForcedSources = self.diaForcedSources.loc[srcIdx[0]]
            alert = packageAlerts.makeAlertDict(
                dia_source_id,
                self.exposure.visitInfo.getObservationReason(),
                self.exposure.visitInfo.getObject(),
                diaSource,
                self.diaObjects.loc[srcIdx[0]],
                objSources,
                objForcedSources,
                ccdCutout,
                ccdCutout,
                ccdCutout)
            self.assertEqual(len(alert), 13)

            self.assertEqual(alert["diaSourceId"], dia_source_id)
            self.assertEqual(alert["diaSource"], diaSource.to_dict())
            self.assertIsNone(alert["observation_reason"])
            self.assertIsNone(alert["target_name"])
            self.assertEqual(alert["cutoutDifference"],
                             cutoutBytes)
            self.assertEqual(alert["cutoutScience"],
                             cutoutBytes)
            self.assertEqual(alert["cutoutTemplate"],
                             cutoutBytes)
            science_cutout = CCDData.read(io.BytesIO(alert["cutoutScience"]),
                                          format="fits")
            template_cutout = CCDData.read(io.BytesIO(alert["cutoutTemplate"]),
                                           format="fits")
            self.assertAlmostEqual(science_cutout.header["ROTPA"],
                                   template_cutout.header["ROTPA"])

    def testMakeAlertDictSchedulerFields(self):
        """Test non-null scheduler fields pass through as expected.

        """
        packageAlerts = PackageAlertsTask()
        dia_source_id = 1234

        for srcIdx, diaSource in self.diaSources.iterrows():
            objSources = self.diaSourceHistory.loc[srcIdx[0]]
            objForcedSources = self.diaForcedSources.loc[srcIdx[0]]
            obs_reason = f"obs_reason_{srcIdx}",
            target = f"target_name_{srcIdx}",
            alert = packageAlerts.makeAlertDict(
                dia_source_id,
                obs_reason,
                target,
                diaSource,
                self.diaObjects.loc[srcIdx[0]],
                objSources,
                objForcedSources,
                None,
                None,
                None)
            self.assertEqual(len(alert), 13)

            self.assertEqual(alert["observation_reason"], obs_reason)
            self.assertEqual(alert["target_name"], target)

    def _makeSsSrc(self, **mpcOrbitUpdates):
        """Make a one-row solar system source catalog with MPCORB columns
        shaped like the ephemeris service output.
        """
        mockAlert = mock_ss_alert(1, 1)
        mpcOrbit = dict(mockAlert["mpc_orbits"], id="1234", u_param=np.nan, nopp=1.0,
                        a=Decimal("2.5"), created_at=0, updated_at=0, fitting_datetime=0)
        mpcOrbit.update(mpcOrbitUpdates)
        row = dict(mockAlert["ssSource"])
        row.update({f"MPCORB_{key}": value for key, value in mpcOrbit.items()})
        return pd.DataFrame({key: [value] for key, value in row.items()})

    def testToAlertValues(self):
        """Test that nulls become None except in floating-point columns, and
        that timestamps become UTC.
        """
        catalog = pd.DataFrame({
            "nullableInt": pd.Series([1, pd.NA], dtype="Int64"),
            "nullableFloat": pd.Series([2.0, pd.NA], dtype="Float64"),
            "float": [3.0, np.nan],
            "bool": pd.Series([True, pd.NA], dtype="boolean"),
            "string": ["a", np.nan],
            "time": pd.Series([0, pd.NaT], dtype="datetime64[ms]"),
        })
        values = _toAlertValues(catalog)

        self.assertTrue((values.dtypes == object).all())
        self.assertEqual(values["nullableInt"].tolist(), [1, None])
        self.assertEqual(values["bool"].tolist(), [True, None])
        self.assertEqual(values["string"].tolist(), ["a", None])
        self.assertEqual(values["time"].tolist(),
                         [pd.Timestamp(0, tz="UTC"), None])
        for name in ["nullableFloat", "float"]:
            self.assertEqual(values[name][0], catalog[name][0])
            self.assertTrue(np.isnan(values[name][1]))

    def testStandardizeMpcOrbits(self):
        """Test converting MPCORB columns to the SDM mpc_orbits types.
        """
        packageAlerts = PackageAlertsTask()
        ssSrc = packageAlerts.standardizeMpcOrbits(self._makeSsSrc(), self.apdbSchema)

        self.assertEqual(ssSrc["MPCORB_u_param"].dtype, "Int32")
        self.assertTrue(pd.isna(ssSrc["MPCORB_u_param"][0]))
        self.assertEqual(ssSrc["MPCORB_nopp"].dtype, "Int32")
        self.assertEqual(ssSrc["MPCORB_nopp"][0], 1)
        self.assertEqual(ssSrc["MPCORB_a"].dtype, np.float64)
        self.assertEqual(ssSrc["MPCORB_a"][0], 2.5)
        self.assertEqual(ssSrc["MPCORB_id"][0], 0)
        # Columns missing from the input are added as null.
        self.assertTrue(np.isnan(ssSrc["MPCORB_earth_moid"][0]))
        # Other columns are kept.
        self.assertEqual(ssSrc["ssObjectId"][0], 1)

        noOrbits = pd.DataFrame({"diaSourceId": [1]})
        self.assertIs(packageAlerts.standardizeMpcOrbits(noOrbits, None), noOrbits)

    def testStandardizeMpcOrbitsInvalid(self):
        """Test that values that do not fit the schema type raise.
        """
        packageAlerts = PackageAlertsTask()
        for name, value in [("u_param", np.int64(-2**63)), ("nopp", 1.5)]:
            with self.subTest(name=name):
                with self.assertRaisesRegex(ValueError, name):
                    packageAlerts.standardizeMpcOrbits(self._makeSsSrc(**{name: value}), self.apdbSchema)
        with self.assertRaisesRegex(ValueError, "mpc_orbits"):
            packageAlerts.standardizeMpcOrbits(self._makeSsSrc(), None)

    def testSerializeStandardizedMpcOrbits(self):
        """Test that an alert built from standardized MPCORB columns
        serializes, with nulls as null.
        """
        packageAlerts = PackageAlertsTask()
        ssSrc = packageAlerts.standardizeMpcOrbits(self._makeSsSrc(), self.apdbSchema)
        ssSrc = _toAlertValues(ssSrc.set_index("diaSourceId"))
        ssSource = ssSrc.loc[[1]].to_dict("records")[0]
        diaSource = pd.Series(mock_alert(1)["diaSource"], dtype=object)
        alert = packageAlerts.makeAlertDict(1, "", "", diaSource, None, None, None,
                                            None, None, None, ssSource=ssSource)

        mpcOrbit = _deserialize_alert(packageAlerts._serializeAlert(alert))["mpc_orbits"]
        self.assertIsNone(mpcOrbit["u_param"])
        self.assertTrue(np.isnan(mpcOrbit["earth_moid"]))
        self.assertEqual(mpcOrbit["nopp"], 1)
        self.assertEqual(mpcOrbit["a"], 2.5)
        self.assertEqual(mpcOrbit["created_at"], datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc))

    def testCutoutRotpa(self):
        """Test that the ROTPA header keyword matches the boresightRotAngle from visitInfo.
        """
        packageAlerts = PackageAlertsTask()

        # Create a cutout using existing test exposure
        sphPoint = self.exposure.getWcs().pixelToSky(self.center)
        cutout = self.exposure.getCutout(sphPoint,
                                         geom.Extent2I(self.cutoutSize,
                                                       self.cutoutSize))

        # Create CCDData cutout
        ccdCutout = packageAlerts.createCcdDataCutout(
            cutout,
            sphPoint,
            self.center,
            geom.Extent2I(self.cutoutSize, self.cutoutSize),
            cutout.getPhotoCalib(),
            1234,
            rotPa=cutout.visitInfo.boresightRotAngle.asDegrees())

        wcs = self.exposure.wcs
        cd_matrix = wcs.getCdMatrix()  # This gets the CD matrix elements
        angle_rad = LocalWcs.computePositionAngle([0],
                                                  [cd_matrix[0, 0]],  # CD1_1
                                                  [cd_matrix[0, 1]],  # CD1_2
                                                  [cd_matrix[1, 0]],  # CD2_1
                                                  [cd_matrix[1, 1]]  # CD2_2
                                                  )
        wcs_pa = geom.Angle(angle_rad.iloc[0], geom.radians).asDegrees()

        cutoutBytes = packageAlerts.streamCcdDataToBytes(ccdCutout)
        with io.BytesIO(cutoutBytes) as bytesIO:
            cutoutFromBytes = CCDData.read(bytesIO, format="fits")

        self.assertIn('ROTPA', cutoutFromBytes.header)
        self.assertAlmostEqual(
            cutoutFromBytes.header['ROTPA'],
            self.exposure.visitInfo.boresightRotAngle.asDegrees())
        self.assertAlmostEqual(
            cutoutFromBytes.header['ROTPA'],
            wcs_pa, places=4)

    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_empty_password(self):
        """ Test that produceAlerts raises if the password is empty or missing.
        """
        self.environ['AP_KAFKA_PRODUCER_PASSWORD'] = ""
        with self.assertRaisesRegex(ValueError, "Kafka password"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

        del self.environ['AP_KAFKA_PRODUCER_PASSWORD']
        with self.assertRaisesRegex(ValueError, "Kafka password"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_empty_username(self):
        """ Test that produceAlerts raises if the username is empty or missing.
        """
        self.environ['AP_KAFKA_PRODUCER_USERNAME'] = ""
        with self.assertRaisesRegex(ValueError, "Kafka username"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

        del self.environ['AP_KAFKA_PRODUCER_USERNAME']
        with self.assertRaisesRegex(ValueError, "Kafka username"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_empty_server(self):
        """ Test that produceAlerts raises if the server is empty or missing.
        """
        self.environ['AP_KAFKA_SERVER'] = ""
        with self.assertRaisesRegex(ValueError, "Kafka server"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

        del self.environ['AP_KAFKA_SERVER']
        with self.assertRaisesRegex(ValueError, "Kafka server"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_empty_topic(self):
        """ Test that produceAlerts raises if the topic is empty or missing.
        """
        self.environ['AP_KAFKA_TOPIC'] = ""
        with self.assertRaisesRegex(ValueError, "Kafka topic"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

        del self.environ['AP_KAFKA_TOPIC']
        with self.assertRaisesRegex(ValueError, "Kafka topic"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)

    @patch('confluent_kafka.Producer')
    @patch.object(PackageAlertsTask, '_server_check')
    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_success(self, mock_server_check, mock_producer):
        """ Test that produceAlerts calls the producer on all provided alerts
        when the alerts are all under the batch size limit.
        """
        packConfig = PackageAlertsConfig(doProduceAlerts=True)
        packageAlerts = PackageAlertsTask(config=packConfig)
        alerts = [mock_alert(1), mock_alert(2), mock_ss_alert(3, 3)]

        # Create a variable and assign it an instance of the patched kafka producer
        producer_instance = mock_producer.return_value
        producer_instance.produce = Mock()
        producer_instance.flush = Mock()
        unix_midpoint = self.exposure.visitInfo.date.toAstropy().tai.unix
        exposure_time = self.exposure.visitInfo.exposureTime
        packageAlerts.produceAlerts(alerts, VISIT, DETECTOR, unix_midpoint, exposure_time)

        self.assertEqual(mock_server_check.call_count, 1)
        self.assertEqual(producer_instance.produce.call_count, len(alerts))
        self.assertEqual(producer_instance.flush.call_count, len(alerts)+1)

    @patch('confluent_kafka.Producer')
    @patch.object(PackageAlertsTask, '_server_check')
    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_produceAlerts_one_failure(self, mock_server_check, mock_producer):
        """ Test that produceAlerts correctly fails on one alert
        and is writing the failure to disk.
        """
        counter = 0

        def mock_produce(*args, **kwargs):
            nonlocal counter
            counter += 1
            if counter == 2:
                raise KafkaException
            else:
                return

        packConfig = PackageAlertsConfig(doProduceAlerts=True, doWriteFailedAlerts=True)
        packageAlerts = PackageAlertsTask(config=packConfig)

        patcher = patch("builtins.open")
        patch_open = patcher.start()
        alerts = [mock_alert(1), mock_alert(2), mock_alert(3), mock_ss_alert(4, 4)]
        unix_midpoint = self.exposure.visitInfo.date.toAstropy().tai.unix
        exposure_time = self.exposure.visitInfo.exposureTime

        producer_instance = mock_producer.return_value
        producer_instance.produce = Mock(side_effect=mock_produce)
        producer_instance.flush = Mock()
        packageAlerts.produceAlerts(alerts, VISIT, DETECTOR, unix_midpoint, exposure_time)

        self.assertEqual(mock_server_check.call_count, 1)
        self.assertEqual(producer_instance.produce.call_count, len(alerts))
        self.assertEqual(patch_open.call_count, 1)
        self.assertIn(f"{VISIT}_{DETECTOR}_2.avro", patch_open.call_args.args[0])
        # Because one produce raises, we call flush one fewer times than in the success
        # test above.
        self.assertEqual(producer_instance.flush.call_count, len(alerts))
        patcher.stop()

    @patch.object(PackageAlertsTask, '_server_check')
    def testRun_without_produce(self, mock_server_check):
        """Test the run method of package alerts with produce set to False and
        doWriteAlerts set to true.
        """
        packConfig = PackageAlertsConfig(doWriteAlerts=True)
        with tempfile.TemporaryDirectory(prefix='alerts') as tempdir:
            packConfig.alertWriteLocation = tempdir
            packageAlerts = PackageAlertsTask(config=packConfig)

            packageAlerts.run(self.diaSources,
                              self.diaObjects,
                              self.diaSourceHistory,
                              self.diaForcedSources,
                              self.exposure,
                              self.exposure,
                              self.exposure)

            self.assertEqual(mock_server_check.call_count, 0)

            with open(os.path.join(tempdir, f"{VISIT}_{DETECTOR}.avro"), 'rb') as f:
                writer_schema, data_stream = \
                    packageAlerts.alertSchema.retrieve_alerts(f)
                data = list(data_stream)

        self.assertEqual(len(data), len(self.diaSources))
        for idx, alert in enumerate(data):
            for key, value in alert["diaSource"].items():
                if isinstance(value, float):
                    if np.isnan(self.diaSources.iloc[idx][key]):
                        self.assertTrue(np.isnan(value))
                    else:
                        self.assertAlmostEqual(
                            1 - value / self.diaSources.iloc[idx][key],
                            0.)
                elif value is None:
                    self.assertTrue(pd.isna(self.diaSources.iloc[idx][key]))
                else:
                    self.assertEqual(value, self.diaSources.iloc[idx][key])
            sphPoint = geom.SpherePoint(alert["diaSource"]["ra"],
                                        alert["diaSource"]["dec"],
                                        geom.degrees)
            pixelPoint = geom.Point2D(alert["diaSource"]["x"], alert["diaSource"]["y"])
            cutout = self.exposure.getCutout(sphPoint,
                                             geom.Extent2I(self.cutoutSize,
                                                           self.cutoutSize))
            ccdCutout = packageAlerts.createCcdDataCutout(
                cutout,
                sphPoint,
                pixelPoint,
                geom.Extent2I(self.cutoutSize, self.cutoutSize),
                cutout.getPhotoCalib(),
                1234,
                rotPa=cutout.visitInfo.boresightRotAngle.asDegrees())

            self.assertEqual(alert["cutoutDifference"],
                             packageAlerts.streamCcdDataToBytes(ccdCutout))

            self.assertEqual(alert["cutoutDifference"],
                             packageAlerts.streamCcdDataToBytes(ccdCutout))

    @patch.object(PackageAlertsTask, '_server_check')
    def testRun_without_produce_use_averagePsf(self, mock_server_check):
        """Test the run method of package alerts with produce set to False and
        doWriteAlerts set to true.
        """
        packConfig = PackageAlertsConfig(doWriteAlerts=True)
        with tempfile.TemporaryDirectory(prefix='alerts') as tempdir:
            packConfig.alertWriteLocation = tempdir
            packConfig.useAveragePsf = True
            packageAlerts = PackageAlertsTask(config=packConfig)

            packageAlerts.run(self.diaSources,
                              self.diaObjects,
                              self.diaSourceHistory,
                              self.diaForcedSources,
                              self.exposure,
                              self.exposure,
                              self.exposure)

            self.assertEqual(mock_server_check.call_count, 0)

            with open(os.path.join(tempdir, f"{VISIT}_{DETECTOR}.avro"), 'rb') as f:
                writer_schema, data_stream = \
                    packageAlerts.alertSchema.retrieve_alerts(f)
                data = list(data_stream)

        self.assertEqual(len(data), len(self.diaSources))
        for idx, alert in enumerate(data):
            for key, value in alert["diaSource"].items():
                if isinstance(value, float):
                    if np.isnan(self.diaSources.iloc[idx][key]):
                        self.assertTrue(np.isnan(value))
                    else:
                        self.assertAlmostEqual(
                            1 - value / self.diaSources.iloc[idx][key],
                            0.)
                elif value is None:
                    self.assertTrue(pd.isna(self.diaSources.iloc[idx][key]))
                else:
                    self.assertEqual(value, self.diaSources.iloc[idx][key])
            sphPoint = geom.SpherePoint(alert["diaSource"]["ra"],
                                        alert["diaSource"]["dec"],
                                        geom.degrees)
            pixelPoint = geom.Point2D(alert["diaSource"]["x"], alert["diaSource"]["y"])
            cutout = self.exposure.getCutout(sphPoint,
                                             geom.Extent2I(self.cutoutSize,
                                                           self.cutoutSize))
            ccdCutout = packageAlerts.createCcdDataCutout(
                cutout,
                sphPoint,
                pixelPoint,
                geom.Extent2I(self.cutoutSize, self.cutoutSize),
                cutout.getPhotoCalib(),
                1234,
                rotPa=cutout.visitInfo.boresightRotAngle.asDegrees())
            self.assertEqual(alert["cutoutDifference"],
                             packageAlerts.streamCcdDataToBytes(ccdCutout))

    @patch.object(PackageAlertsTask, 'produceAlerts')
    @patch('confluent_kafka.Producer')
    @patch.object(PackageAlertsTask, '_server_check')
    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def testRun_with_produce(self, mock_produceAlerts, mock_server_check, mock_producer):
        """Test that packageAlerts calls produceAlerts when doProduceAlerts
        is set to True.
        """
        packConfig = PackageAlertsConfig(doProduceAlerts=True)
        packageAlerts = PackageAlertsTask(config=packConfig)

        packageAlerts.run(self.diaSources,
                          self.diaObjects,
                          self.diaSourceHistory,
                          self.diaForcedSources,
                          self.exposure,
                          self.exposure,
                          self.exposure)
        self.assertEqual(mock_server_check.call_count, 1)
        self.assertEqual(mock_produceAlerts.call_count, 1)

    def test_serialize_alert_round_trip(self):
        """Test that values in the alert packet exactly round trip.
        """
        packClass = PackageAlertsConfig()
        packageAlerts = PackageAlertsTask(config=packClass)

        alert = mock_ss_alert(1, 1)
        serialized = PackageAlertsTask._serializeAlert(packageAlerts, alert)
        deserialized = _deserialize_alert(serialized)
        for table in ['diaSource', 'ssSource', 'mpc_orbits']:
            for field in alert[table]:
                self.assertEqual(alert[table][field], deserialized[table][field])

        self.assertEqual(1, deserialized["diaSourceId"])

    @unittest.skipIf(confluent_kafka is None, 'Kafka is not enabled')
    def test_server_check(self):

        with self.assertRaisesRegex(KafkaException, "_TRANSPORT"):
            packConfig = PackageAlertsConfig(doProduceAlerts=True)
            PackageAlertsTask(config=packConfig)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
