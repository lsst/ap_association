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

import os
import unittest
from unittest import mock

import numpy as np

from lsst.ap.association.transformDiaSourceCatalog import (TransformDiaSourceCatalogConfig,
                                                           TransformDiaSourceCatalogTask)
from lsst.afw.cameraGeom.testUtils import DetectorWrapper
import lsst.daf.base as dafBase
import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.geom as geom
import lsst.meas.base.tests as measTests
from lsst.pipe.base import Struct
import lsst.utils.tests

from lsst.ap.association.transformDiaSourceCatalog import UnpackApdbFlags, useTrailCentroids

TESTDIR = os.path.abspath(os.path.dirname(__file__))


class TestTransformDiaSourceCatalogTask(unittest.TestCase):
    def setUp(self):
        # Create an instance of random generator with fixed seed.
        rng = np.random.default_rng(1234)

        self.nSources = 10
        # Default PSF size (psfDim in makeEmptyExposure) in TestDataset results
        # in an 18 pixel wide source box.
        self.bboxSize = 18
        self.yLoc = 100
        self.bbox = geom.Box2I(geom.Point2I(0, 0),
                               geom.Extent2I(1024, 1153))
        dataset = measTests.TestDataset(self.bbox)
        for srcIdx in range(self.nSources-1):
            # Place sources at (index, yLoc), so we can distinguish them later.
            dataset.addSource(100000.0, geom.Point2D(srcIdx, self.yLoc))
        # Ensure the last source has no peak `significance` field.
        dataset.addSource(100000.0, geom.Point2D(srcIdx+1, self.yLoc), setPeakSignificance=False)
        schema = dataset.makeMinimalSchema()
        schema.addField("base_PixelFlags_flag", type="Flag")
        schema.addField("base_PixelFlags_flag_offimage", type="Flag")
        schema.addField("sky_source", type="Flag", doc="Sky objects.")
        schema.addField("reliability", doc="real/bogus score of this source", type=float)
        self.exposure, self.inputCatalog = dataset.realize(10.0, schema, randomSeed=1234)
        # Create schemas for use in initializing the TransformDiaSourceCatalog task.
        self.initInputs = {"diaSourceSchema": Struct(schema=schema)}
        self.initInputsBadFlags = {"diaSourceSchema": Struct(schema=dataset.makeMinimalSchema())}

        self.inputCatalog["reliability"] = rng.random(self.nSources, dtype=np.float32)

        self.expId = 4321
        self.date = dafBase.DateTime(nsecs=1400000000 * 10**9)
        detector = DetectorWrapper(id=23, bbox=self.exposure.getBBox()).detector
        visit = afwImage.VisitInfo(
            id=self.expId,
            exposureTime=200.,
            date=self.date)
        self.exposure.info.id = self.expId + (10000*detector.getId())
        self.exposure.setDetector(detector)
        self.exposure.info.setVisitInfo(visit)
        self.band = 'g'
        self.exposure.setFilter(afwImage.FilterLabel(band=self.band, physical='g.MP9401'))
        scale = 2
        scaleErr = 1
        self.photoCalib = afwImage.PhotoCalib(scale, scaleErr)
        self.exposure.setPhotoCalib(self.photoCalib)

        self.config = TransformDiaSourceCatalogConfig()
        self.config.flagMap = os.path.join(TESTDIR, "data", "test-flag-map.yaml")
        self.config.functorFile = os.path.join(TESTDIR,
                                               "data",
                                               "testDiaSource.yaml")

    def test_run(self):
        """Test output dataFrame is created and values are correctly inserted
        from the exposure.
        """
        transformTask = TransformDiaSourceCatalogTask(initInputs=self.initInputs,
                                                      config=self.config)
        result = transformTask.run(self.inputCatalog,
                                   self.exposure,
                                   self.band)

        self.assertEqual(len(result.diaSourceTable), len(self.inputCatalog))
        np.testing.assert_array_equal(result.diaSourceTable["bboxSize"], [self.bboxSize]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["visit"],
                                      [self.exposure.visitInfo.id]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["detector"],
                                      [self.exposure.detector.getId()]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["band"], [self.band]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["midpointMjdTai"],
                                      [self.date.get(system=dafBase.DateTime.MJD)]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["exposureTime"],
                                      [self.exposure.visitInfo.exposureTime]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["diaObjectId"], [0]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["x"], np.arange(self.nSources))
        # The final snr value should be NaN because it doesn't have a peak significance field.
        expect_snr = [397.887353515625]*9
        expect_snr.append(np.nan)
        # Have to use allclose because assert_array_equal doesn't support equal_nan.
        np.testing.assert_allclose(result.diaSourceTable["snr"], expect_snr, equal_nan=True, rtol=0)
        np.testing.assert_array_equal(result.diaSourceTable["templateInstrument"],
                                      ["UNKNOWN"]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["mixedInstruments"], [False]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["templateVersion"], [0]*self.nSources)

    def test_run_template_instrument(self):
        """Test that the template instrument columns follow the instruments
        of the science image and the template.
        """
        self.config.doUseSchema = True
        transformTask = TransformDiaSourceCatalogTask(initInputs=self.initInputs,
                                                      config=self.config)
        # instrument, templateInstrument, expected column values
        cases = [("LSSTCam", "LSSTCam", ("LSSTCam", False, 0)),
                 ("LSSTCam", "LSSTComCam", ("LSSTComCam", True, 1)),
                 ("LSSTCam", None, ("UNKNOWN", False, 0)),
                 ("LSSTCam", "UNKNOWN", ("UNKNOWN", False, 0)),
                 (None, "LSSTComCam", ("LSSTComCam", False, 0))]
        for instrument, templateInstrument, expected in cases:
            with self.subTest(instrument=instrument, templateInstrument=templateInstrument):
                result = transformTask.run(self.inputCatalog, self.exposure, self.band,
                                           instrument=instrument, templateInstrument=templateInstrument)
                table = result.diaSourceTable
                for name, value in zip(("templateInstrument", "mixedInstruments", "templateVersion"),
                                       expected):
                    np.testing.assert_array_equal(table[name], [value]*self.nSources, err_msg=name)

    def test_connections_image_type(self):
        """Test that input_image_type sets the storage class of diffIm."""
        for image_type, storageClass in [("legacy", "ExposureF"), ("future", "DifferenceImage")]:
            with self.subTest(image_type=image_type):
                self.config.input_image_type = image_type
                connections = self.config.connections.ConnectionsClass(config=self.config)
                self.assertEqual(connections.diffIm.storageClass, storageClass)

    def test_run_quantum_future(self):
        """Test that runQuantum passes run() the legacy form of a
        future-mode difference image, the science instrument, and the
        instrument recorded for the template, if any.
        """
        self.config.input_image_type = "future"
        task = TransformDiaSourceCatalogTask(initInputs=self.initInputs, config=self.config)
        for recorded in (True, False):
            with self.subTest(recorded=recorded):
                diffIm = mock.Mock()
                diffIm.to_legacy.return_value = self.exposure
                if recorded:
                    diffIm.templates = [mock.Mock(instrument="LSSTComCam")]
                else:
                    # Accessing the templates of an image without them raises.
                    del diffIm.templates
                butlerQC = mock.Mock()
                butlerQC.get.return_value = {"diaSourceCat": self.inputCatalog, "diffIm": diffIm}
                butlerQC.quantum.dataId = {"band": self.band, "instrument": "LSSTCam"}
                with mock.patch.object(task, "run") as run:
                    task.runQuantum(butlerQC, mock.Mock(), mock.Mock())
                kwargs = run.call_args.kwargs
                self.assertIs(kwargs["diffIm"], self.exposure)
                self.assertEqual(kwargs["band"], self.band)
                self.assertEqual(kwargs["instrument"], "LSSTCam")
                self.assertEqual(kwargs.get("templateInstrument"), "LSSTComCam" if recorded else None)

    def test_run_with_apdb_schema(self):
        """Test output dataFrame is created and values are correctly inserted
        from the exposure.
        """
        self.config.doUseSchema = True
        transformTask = TransformDiaSourceCatalogTask(initInputs=self.initInputs,
                                                      config=self.config)
        result = transformTask.run(self.inputCatalog,
                                   self.exposure,
                                   self.band)

        self.assertEqual(len(result.diaSourceTable), len(self.inputCatalog))
        np.testing.assert_array_equal(result.diaSourceTable["bboxSize"], [self.bboxSize]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["visit"],
                                      [self.exposure.visitInfo.id]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["detector"],
                                      [self.exposure.detector.getId()]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["band"], [self.band]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["midpointMjdTai"],
                                      [self.date.get(system=dafBase.DateTime.MJD)]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["exposureTime"],
                                      [self.exposure.visitInfo.exposureTime]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["diaObjectId"], [0]*self.nSources)
        np.testing.assert_array_equal(result.diaSourceTable["x"], np.arange(self.nSources))
        # The final snr value should be NaN because it doesn't have a peak significance field.
        expect_snr = [397.887353515625]*9
        expect_snr.append(np.nan)
        # Downcast to single precision to match `sdm_schemas`
        expect_snr = np.array(expect_snr, dtype=np.float32)
        # Have to use allclose because assert_array_equal doesn't support equal_nan.
        np.testing.assert_allclose(result.diaSourceTable["snr"], expect_snr, equal_nan=True, rtol=0)

    def test_run_dia_source_wrong_flags(self):
        """Test that the proper errors are thrown when requesting flag columns
        that are not in the input schema.
        """
        with self.assertRaises(KeyError):
            TransformDiaSourceCatalogTask(initInputs=self.initInputsBadFlags)

    def test_computeBBoxSize(self):
        transform = TransformDiaSourceCatalogTask(initInputs=self.initInputs,
                                                  config=self.config)
        boxSizes = transform.computeBBoxSizes(self.inputCatalog)

        for size in boxSizes:
            self.assertEqual(size, self.bboxSize)
        self.assertEqual(len(boxSizes), self.nSources)

    def test_flag_existence_check(self):
        unpacker = UnpackApdbFlags(self.config.flagMap, "DiaSource")

        self.assertTrue(unpacker.flagExists('base_PixelFlags_flag'))
        self.assertFalse(unpacker.flagExists(''))
        with self.assertRaisesRegex(ValueError, 'column doesNotExist not in flag map'):
            unpacker.flagExists('base_PixelFlags_flag', columnName='doesNotExist')

    def test_flag_bitmask(self):
        """Test that we get the expected bitmask back from supplied flag names.
        """
        unpacker = UnpackApdbFlags(self.config.flagMap, "DiaSource")

        with self.assertRaisesRegex(ValueError, "flag '' not included"):
            unpacker.makeFlagBitMask([''])
        with self.assertRaisesRegex(ValueError, 'column doesNotExist not in flag map'):
            unpacker.makeFlagBitMask(['base_PixelFlags_flag'], columnName='doesNotExist')
        self.assertEqual(unpacker.makeFlagBitMask(['base_PixelFlags_flag']), np.uint64(1))
        self.assertEqual(unpacker.makeFlagBitMask(['base_PixelFlags_flag_offimage']), np.uint64(4))
        self.assertEqual(unpacker.makeFlagBitMask(['base_PixelFlags_flag',
                                                   'base_PixelFlags_flag_offimage']),
                         np.uint64(5))


class TestTrailCentroids(unittest.TestCase):
    """Test the use of trail centroids for DiaSources with accepted trail
    fits.
    """

    def _makeCatalog(self):
        """Return an exposure and six sources: two sky sources, two without a
        trail fit, a rejected fit, and an accepted fit.
        """
        dataset = measTests.TestDataset(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(200, 200)))
        for srcIdx in range(6):
            dataset.addSource(100000.0, geom.Point2D(20*srcIdx + 20, 100))
        schema = dataset.makeMinimalSchema()
        schema.addField("base_PixelFlags_flag", type="Flag")
        schema.addField("base_PixelFlags_flag_offimage", type="Flag")
        schema.addField("sky_source", type="Flag", doc="Sky objects.")
        schema.addField("ext_trailedSources_Veres_algorithmKey", type="I", doc="Final trail algorithm.")
        schema.addField("ext_trailedSources_Veres_flag_algorithm", type="Flag",
                        doc="Final trail algorithm failed.")
        schema.addField("ext_trailedSources_Veres_length", type="D", doc="Veres length.")
        schema.addField("ext_trailedSources_Veres_npixels", type="I", doc="Veres pixels.")
        for name in ["x", "y", "xErr", "yErr", "x_y_Cov"]:
            schema.addField(f"ext_trailedSources_Veres_centroid_{name}", type="D", doc=f"Veres {name}.")
        exposure, catalog = dataset.realize(10.0, schema, randomSeed=1234)
        exposure.info.setVisitInfo(afwImage.VisitInfo(id=1, exposureTime=30.,
                                                      date=dafBase.DateTime(nsecs=1400000000 * 10**9)))
        exposure.setDetector(DetectorWrapper(id=23, bbox=exposure.getBBox()).detector)
        for i, record in enumerate(catalog):
            record["sky_source"] = i < 2
            record["ext_trailedSources_Veres_algorithmKey"] = 1
        for record, flag in [(catalog[4], True), (catalog[5], False)]:
            record["ext_trailedSources_Veres_algorithmKey"] = 3
            record["ext_trailedSources_Veres_flag_algorithm"] = flag
            record["ext_trailedSources_Veres_centroid_x"] = record.getX() + 1.5
            record["ext_trailedSources_Veres_centroid_y"] = record.getY() - 1.5
            record["ext_trailedSources_Veres_centroid_xErr"] = 0.2
            record["ext_trailedSources_Veres_centroid_yErr"] = 0.3
            record["ext_trailedSources_Veres_centroid_x_y_Cov"] = 0.01
        # Values of a fit that is not accepted are cleared by the plugin.
        catalog[5]["ext_trailedSources_Veres_length"] = 12.0
        catalog[5]["ext_trailedSources_Veres_npixels"] = 300
        return exposure, catalog

    def test_useTrailCentroids(self):
        """Test that only accepted fits change the centroid and coordinates.
        """
        exposure, catalog = self._makeCatalog()
        flagKey = catalog.getCentroidSlot().getFlagKey()
        for record in catalog:
            record.set(flagKey, True)
        before = catalog.copy(deep=True)
        wcs = exposure.getWcs()
        result = useTrailCentroids(catalog, wcs)

        # The input is not modified.
        np.testing.assert_array_equal(catalog["slot_Centroid_x"], before["slot_Centroid_x"])
        self.assertTrue(all(record.getCentroidFlag() for record in catalog))
        self.assertEqual([record.getCentroidFlag() for record in result], [True]*5 + [False])
        for i in range(5):
            self.assertEqual(result[i].getCentroid(), before[i].getCentroid())
            self.assertEqual(result[i].getCoord(), before[i].getCoord())
        accepted = result[5]
        trail = geom.Point2D(accepted["ext_trailedSources_Veres_centroid_x"],
                             accepted["ext_trailedSources_Veres_centroid_y"])
        self.assertEqual(accepted.getCentroid(), trail)
        np.testing.assert_allclose(accepted.getCentroidErr(), [[0.04, 0.01], [0.01, 0.09]], rtol=1e-6)
        self.assertEqual(accepted.getCoord(), wcs.pixelToSky(trail))
        jacobian = wcs.linearizePixelToSky(trail, geom.radians).getLinear().getMatrix()
        skyCov = jacobian @ np.array([[0.04, 0.01], [0.01, 0.09]]) @ jacobian.T
        self.assertAlmostEqual(accepted["coord_raErr"], np.sqrt(skyCov[0, 0]), delta=1e-6*skyCov[0, 0]**0.5)
        self.assertAlmostEqual(accepted["coord_decErr"], np.sqrt(skyCov[1, 1]), delta=1e-6*skyCov[1, 1]**0.5)

        # Without accepted fits, or without trail fields, nothing is copied.
        notAccepted = before[:5].copy(deep=True)
        self.assertIs(useTrailCentroids(notAccepted, wcs), notAccepted)
        plain = afwTable.SourceCatalog(measTests.TestDataset.makeMinimalSchema())
        self.assertIs(useTrailCentroids(plain, wcs), plain)

    def test_run(self):
        """Test that the task reports the trail values and centroid of the
        accepted fit only.
        """
        exposure, catalog = self._makeCatalog()
        config = TransformDiaSourceCatalogConfig()
        config.flagMap = os.path.join(TESTDIR, "data", "test-flag-map.yaml")
        config.functorFile = os.path.join(TESTDIR, "data", "testDiaSourceTrail.yaml")
        config.doRemoveSkySources = True
        task = TransformDiaSourceCatalogTask(initInputs={"diaSourceSchema": Struct(schema=catalog.schema)},
                                             config=config)
        result = task.run(catalog, exposure, "g").diaSourceTable

        self.assertEqual(len(result), 4)
        np.testing.assert_array_equal(result["trailAlgorithm"], [1, 1, 3, 3])
        np.testing.assert_array_equal(result["trail_flag"], [False, False, True, False])
        np.testing.assert_array_equal(result["trailLength"], [np.nan, np.nan, np.nan, 12.0])
        np.testing.assert_array_equal(result["trailNdata"], [0, 0, 0, 300])
        np.testing.assert_array_equal(result["x"][:3], catalog["slot_Centroid_x"][2:5])
        accepted = catalog[5]
        self.assertEqual((result["x"].iloc[3], result["y"].iloc[3]),
                         (accepted["ext_trailedSources_Veres_centroid_x"],
                          accepted["ext_trailedSources_Veres_centroid_y"]))
        sky = exposure.getWcs().pixelToSky(result["x"].iloc[3], result["y"].iloc[3])
        self.assertAlmostEqual(result["ra"].iloc[3], sky.getRa().asDegrees(), places=10)
        self.assertAlmostEqual(result["dec"].iloc[3], sky.getDec().asDegrees(), places=10)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
