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
import pandas as pd

from lsst.ap.association.transformDiaSourceCatalog import (TransformDiaSourceCatalogConfig,
                                                           TransformDiaSourceCatalogTask)
from lsst.afw.cameraGeom.testUtils import DetectorWrapper
import lsst.daf.base as dafBase
import lsst.afw.image as afwImage
import lsst.geom as geom
import lsst.meas.base.tests as measTests
from lsst.pipe.base import Struct
import lsst.utils.tests

from lsst.ap.association.transformDiaSourceCatalog import UnpackApdbFlags, applyTrailMeasurements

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


class TestApplyTrailMeasurements(unittest.TestCase):
    """Test the trail columns and positions of standardized DiaSources.
    """

    def _makeInputs(self):
        """Return measured sources and DiaSources for five sources: Naive
        only, Naive failed, Naive could not run, Veres rejected, and Veres
        accepted.
        """
        diaSourceDf = pd.DataFrame({
            "ext_trailedSources_Veres_algorithmKey": [1, 2, 0, 3, 3],
            "ext_trailedSources_Veres_flag_algorithm": [False, True, True, True, False],
            "ext_trailedSources_Veres_centroid_x": [np.nan, np.nan, np.nan, 5.0, 15.0],
            "ext_trailedSources_Veres_centroid_y": [np.nan, np.nan, np.nan, 6.0, 16.0],
            "ext_trailedSources_Veres_centroid_xErr": [np.nan, np.nan, np.nan, 0.5, 0.25],
            "ext_trailedSources_Veres_centroid_yErr": [np.nan, np.nan, np.nan, 0.5, 0.75],
            "ext_trailedSources_Veres_ra": [np.nan, np.nan, np.nan, 10.0, 20.0],
            "ext_trailedSources_Veres_dec": [np.nan, np.nan, np.nan, -10.0, -20.0],
            "ext_trailedSources_Veres_raErr": [np.nan, np.nan, np.nan, 1e-4, 2e-4],
            "ext_trailedSources_Veres_decErr": [np.nan, np.nan, np.nan, 1e-4, 3e-4],
            "ext_trailedSources_Veres_ra_dec_Cov": [np.nan, np.nan, np.nan, 1e-9, 1e-8],
        }, index=[3, 4, 7, 8, 9])
        df = pd.DataFrame({
            "x": [1.0, 2.0, 3.0, 4.0, 5.0],
            "y": [1.5, 2.5, 3.5, 4.5, 5.5],
            "xErr": [0.1]*5,
            "yErr": [0.2]*5,
            "ra": [1.0, 2.0, 3.0, 4.0, 5.0],
            "dec": [-1.0, -2.0, -3.0, -4.0, -5.0],
            "raErr": [1e-5]*5,
            "decErr": [2e-5]*5,
            "ra_dec_Cov": [1e-11]*5,
            "trailAlgorithm": [1, 2, 0, 3, 3],
            "trailLength": [3.0, np.nan, np.nan, 40.0, 12.0],
            "trailFlux": [10.0, np.nan, np.nan, 20.0, 30.0],
            "trailNdata": [0, 0, 0, 400, 200],
            "trail_flag": [False, True, True, True, False],
            "trail_flag_edge": [False, False, False, True, True],
        })
        return df, diaSourceDf

    def test_apply(self):
        """Test the trail states and positions of each kind of source.
        """
        df, diaSourceDf = self._makeInputs()
        before = df.copy()
        applyTrailMeasurements(df, diaSourceDf)

        # trailAlgorithm and trail_flag come from the plugin unchanged.
        np.testing.assert_array_equal(df["trailAlgorithm"], before["trailAlgorithm"])
        np.testing.assert_array_equal(df["trail_flag"], before["trail_flag"])
        np.testing.assert_array_equal(df["trail_flag_edge"], [False, False, False, False, True])
        np.testing.assert_array_equal(df["trailNdata"], [0, 0, 0, 0, 200])
        np.testing.assert_array_equal(df["trailLength"], [np.nan, np.nan, np.nan, np.nan, 12.0])
        np.testing.assert_array_equal(df["trailFlux"], [np.nan, np.nan, np.nan, np.nan, 30.0])

        # Only the accepted fit replaces the position.
        for column in before.columns[:9]:
            np.testing.assert_array_equal(df[column][:4], before[column][:4], err_msg=column)
        accepted = df.iloc[4]
        self.assertEqual((accepted["x"], accepted["y"]), (15.0, 16.0))
        self.assertEqual((accepted["xErr"], accepted["yErr"]), (0.25, 0.75))
        self.assertEqual((accepted["ra"], accepted["dec"]), (20.0, -20.0))
        self.assertEqual((accepted["raErr"], accepted["decErr"]), (2e-4, 3e-4))
        self.assertEqual(accepted["ra_dec_Cov"], 1e-8)

    def test_length_mismatch(self):
        """Test that DiaSources must be row-matched to the measured sources.
        """
        df, diaSourceDf = self._makeInputs()
        with self.assertRaises(RuntimeError):
            applyTrailMeasurements(df, diaSourceDf.iloc[1:])

    def test_run(self):
        """Test that the task applies the trail columns after removing sky
        sources.
        """
        nSources = 6
        dataset = measTests.TestDataset(geom.Box2I(geom.Point2I(0, 0), geom.Extent2I(200, 200)))
        for srcIdx in range(nSources):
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
        schema.addField("ext_trailedSources_Veres_centroid_x", type="D", doc="Veres x.")
        schema.addField("ext_trailedSources_Veres_centroid_y", type="D", doc="Veres y.")
        exposure, catalog = dataset.realize(10.0, schema, randomSeed=1234)
        exposure.info.setVisitInfo(afwImage.VisitInfo(id=1, exposureTime=30.,
                                                      date=dafBase.DateTime(nsecs=1400000000 * 10**9)))
        exposure.setDetector(DetectorWrapper(id=23, bbox=exposure.getBBox()).detector)
        for i, record in enumerate(catalog):
            record["sky_source"] = i < 2
            record["ext_trailedSources_Veres_algorithmKey"] = 1
        # The last source has an accepted fit.
        record["ext_trailedSources_Veres_algorithmKey"] = 3
        record["ext_trailedSources_Veres_length"] = 12.0
        record["ext_trailedSources_Veres_npixels"] = 300
        record["ext_trailedSources_Veres_centroid_x"] = 121.5
        record["ext_trailedSources_Veres_centroid_y"] = 98.5

        config = TransformDiaSourceCatalogConfig()
        config.flagMap = os.path.join(TESTDIR, "data", "test-flag-map.yaml")
        config.functorFile = os.path.join(TESTDIR, "data", "testDiaSourceTrail.yaml")
        config.doRemoveSkySources = True
        task = TransformDiaSourceCatalogTask(initInputs={"diaSourceSchema": Struct(schema=schema)},
                                             config=config)
        result = task.run(catalog, exposure, "g").diaSourceTable

        self.assertEqual(len(result), nSources - 2)
        np.testing.assert_array_equal(result["trailAlgorithm"], [1, 1, 1, 3])
        np.testing.assert_array_equal(result["trail_flag"], [False, False, False, False])
        np.testing.assert_array_equal(result["trailLength"], [np.nan, np.nan, np.nan, 12.0])
        np.testing.assert_array_equal(result["trailNdata"], [0, 0, 0, 300])
        np.testing.assert_array_equal(result["x"][:3], catalog["slot_Centroid_x"][2:5])
        self.assertEqual((result["x"].iloc[3], result["y"].iloc[3]), (121.5, 98.5))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
