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

import numpy as np
import pandas as pd
import unittest
import unittest.mock

from lsst.afw.cameraGeom.testUtils import DetectorWrapper
import lsst.afw.geom as afwGeom
import lsst.afw.image as afwImage
import lsst.afw.math as afwMath
import lsst.daf.base as dafBase
import lsst.meas.algorithms as measAlg
from lsst.ap.association import DiaForcedSourceTask
from lsst.meas.base import IdGenerator
import lsst.utils.tests


def make_ap_corr_map(bbox, coefficients):
    """Make an aperture correction map for ``base_PsfFlux``.

    Parameters
    ----------
    bbox : `lsst.geom.Box2I`
        Bounding box of the image.
    coefficients : `numpy.ndarray`
        Chebyshev coefficients of the correction, indexed by y and x order.

    Returns
    -------
    apCorrMap : `lsst.afw.image.ApCorrMap`
        Map with the correction and a zero correction uncertainty.
    """
    apCorrMap = afwImage.ApCorrMap()
    apCorrMap["base_PsfFlux_instFlux"] = afwMath.ChebyshevBoundedField(bbox, coefficients)
    apCorrMap["base_PsfFlux_instFluxErr"] = afwMath.ChebyshevBoundedField(bbox, np.zeros((1, 1)))
    return apCorrMap


def create_test_dia_objects(n_points, wcs, startPos=100):
    """Create dummy DIASources or DIAObjects for use in our tests.

    Parameters
    ----------
    n_points : `int`
        Number of DiaObject test points to create.
    wcs : `lsst.afw.geom.SkyWcs`
        Wcs to convert RA/Dec to pixel x/y.
    startPos : `int`
        Start position to iterate from when creating test DiaObjects

    Returns
    -------
    test_points : `pandas.DataFrame`
        Catalog of points to test.
    """
    ids = np.arange(n_points, dtype=np.int64)
    points = [wcs.pixelToSky(startPos + src_idx, startPos + src_idx) for src_idx in ids]
    ra = np.array([point.getRa().asDegrees() for point in points], dtype=float)
    dec = np.array([point.getDec().asDegrees() for point in points], dtype=float)
    rng = np.random.default_rng(1234)
    maxSources = 10
    nDiaSources = rng.integers(1, maxSources, size=n_points)

    objects = pd.DataFrame({
        "diaObjectId": ids,
        "ra": ra,
        "dec": dec,
        "nDiaSources": nDiaSources,
    })

    return objects


class TestDiaForcedSource(unittest.TestCase):

    def setUp(self):
        # metadata taken from CFHT data
        # v695856-e0/v695856-e0-c000-a00.sci_img.fits
        self.metadata = dafBase.PropertySet()

        self.metadata.set("SIMPLE", "T")
        self.metadata.set("BITPIX", -32)
        self.metadata.set("NAXIS", 2)
        self.metadata.set("NAXIS1", 1024)
        self.metadata.set("NAXIS2", 1153)
        self.metadata.set("RADECSYS", 'FK5')
        self.metadata.set("EQUINOX", 2000.)

        self.metadata.setDouble("CRVAL1", 215.604025685476)
        self.metadata.setDouble("CRVAL2", 53.1595451514076)
        self.metadata.setDouble("CRPIX1", 1109.99981456774)
        self.metadata.setDouble("CRPIX2", 560.018167811613)
        self.metadata.set("CTYPE1", 'RA---SIN')
        self.metadata.set("CTYPE2", 'DEC--SIN')

        self.metadata.setDouble("CD1_1", 5.10808596133527E-05)
        self.metadata.setDouble("CD1_2", 1.85579539217196E-07)
        self.metadata.setDouble("CD2_2", -5.10281493481982E-05)
        self.metadata.setDouble("CD2_1", -8.27440751733828E-07)

        self.wcs = afwGeom.makeSkyWcs(self.metadata)

        self.calibration = 10000
        self.calibrationErr = 100
        self.exposureId = 1234
        self.exposureTime = 200.
        self.imageSize = [1024, 1153]
        self.dateTime = "2014-05-13T17:00:00.000000000"

        # Make images  with one source in them and distinct values and
        # variance for each image.
        # Direct Image
        source_image = afwImage.MaskedImageF(
            lsst.geom.ExtentI(self.imageSize[0] + 1, self.imageSize[1] + 1))
        source_image.image[100, 100, afwImage.LOCAL] = 10
        source_image.getVariance().set(1)
        bbox = lsst.geom.BoxI(
            lsst.geom.PointI(1, 1),
            lsst.geom.ExtentI(self.imageSize[0],
                              self.imageSize[1]))
        masked_image = afwImage.MaskedImageF(source_image, bbox, afwImage.LOCAL)
        self.exposure = afwImage.makeExposure(masked_image, self.wcs)

        detector = DetectorWrapper(
            id=23, bbox=self.exposure.getBBox()).detector
        visit = afwImage.VisitInfo(
            exposureTime=self.exposureTime,
            date=dafBase.DateTime(self.dateTime,
                                  dafBase.DateTime.Timescale.TAI))
        self.exposure.info.id = self.exposureId
        self.exposure.setDetector(detector)
        self.exposure.info.setVisitInfo(visit)
        self.exposure.setFilter(afwImage.FilterLabel(band='g', physical='g.MP9401'))
        self.exposure.setPhotoCalib(afwImage.PhotoCalib(self.calibration, self.calibrationErr))

        # Difference Image
        source_image = afwImage.MaskedImageF(
            lsst.geom.ExtentI(self.imageSize[0] + 1, self.imageSize[1] + 1))
        source_image.image[100, 100, afwImage.LOCAL] = 20
        source_image.getVariance().set(2)
        bbox = lsst.geom.BoxI(
            lsst.geom.PointI(1, 1),
            lsst.geom.ExtentI(self.imageSize[0],
                              self.imageSize[1]))
        masked_image = afwImage.MaskedImageF(source_image, bbox, afwImage.LOCAL)
        self.diffim = afwImage.makeExposure(masked_image, self.wcs)
        self.diffim.info.id = self.exposureId
        self.diffim.setDetector(detector)
        self.diffim.info.setVisitInfo(visit)
        self.diffim.setFilter(afwImage.FilterLabel(band='g', physical='g.MP9401'))
        self.diffim.setPhotoCalib(afwImage.PhotoCalib(self.calibration, self.calibrationErr))

        FWHM = 5
        psf = measAlg.DoubleGaussianPsf(15, 15, FWHM/(2*np.sqrt(2*np.log(2))))
        self.exposure.setPsf(psf)
        self.diffim.setPsf(psf)

        self.testDiaObjects = create_test_dia_objects(5, self.wcs)
        # Add additional diaObjects that are outside of the above difference
        # and calexp visit images.
        objects = [
            (10000000, self.wcs.pixelToSky(-100000, -100000)),  # xy outside
            (10000001, self.wcs.pixelToSky(100, -100000)),  # y outside
            (10000002, self.wcs.pixelToSky(-100000, 100)),  # x outside
        ]
        rng = np.random.default_rng(1234)
        extra = pd.DataFrame({
            "diaObjectId": np.array([id for id, point in objects], dtype=np.int64),
            "ra": [point.getRa().asDegrees() for id, point in objects],
            "dec": [point.getDec().asDegrees() for id, point in objects],
            "nDiaSources": rng.integers(1, 5, size=len(objects)),
        })
        self.testDiaObjects = pd.concat([self.testDiaObjects, extra], ignore_index=True)
        # Ids of objects that were "updated" during "ap_association"
        # processing.
        self.updatedTestIds = np.array([1, 2, 3, 4, 10000001], dtype=np.uint64)
        # Only the objects actually on the image are measured.
        self.expectedDiaForcedSources = 5

        self.expected_n_columns = 14

    def testRun(self):
        """Test that forced source catalogs are successfully created and have
        sensible values.
        """
        test_objects = self.testDiaObjects.copy()
        test_objects.set_index("diaObjectId", inplace=True, drop=False)
        dfs = DiaForcedSourceTask()
        dia_forced_sources = dfs.run(
            test_objects, self.updatedTestIds, self.exposure, self.diffim, IdGenerator())

        direct_values = [199854.48417094944, 160097.40719241602,
                         82299.17897267535, 27148.604434624354,
                         5746.988388215507]
        direct_var = [75214.39252] * 5
        diff_values = [399708.9683418989, 320194.81438483205,
                       164598.3579453507, 54297.20886924871,
                       11493.976776431015]
        diff_var = [106369.21398772747] * 5

        self.assertEqual(len(dia_forced_sources), self.expectedDiaForcedSources)
        self.assertNotIn(10000001, dia_forced_sources["diaObjectId"].to_numpy())
        self.assertEqual(len(dia_forced_sources.columns),
                         self.expected_n_columns)

        for (diaFS_id, diaFS), dirVal, diffVal, dirVar, diffVar in zip(dia_forced_sources.iterrows(),
                                                                       direct_values,
                                                                       diff_values,
                                                                       direct_var,
                                                                       diff_var):
            self.assertAlmostEqual(diaFS["psfFlux"] / diffVal, 1.)
            self.assertAlmostEqual(diaFS["psfFluxErr"] / diffVar, 1.)

            self.assertAlmostEqual(diaFS["scienceFlux"] / dirVal, 1.)
            self.assertAlmostEqual(diaFS["scienceFluxErr"] / dirVar, 1.)

            self.assertEqual(diaFS["visit"], self.exposure.visitInfo.id)
            self.assertEqual(diaFS["detector"], self.exposure.detector.getId())

    def _makeRowOfTestObjects(self):
        """Make objects on a row of the test images, at x = 100 to 500."""
        pixels = [lsst.geom.Point2I(100 + 100*i, 200) for i in range(5)]
        points = [self.wcs.pixelToSky(lsst.geom.Point2D(pixel)) for pixel in pixels]
        test_objects = pd.DataFrame({
            "diaObjectId": np.arange(5, dtype=np.int64),
            "ra": [point.getRa().asDegrees() for point in points],
            "dec": [point.getDec().asDegrees() for point in points],
            "nDiaSources": 5,
        })
        return test_objects.set_index("diaObjectId", drop=False), pixels

    def testBadFlagsRemoved(self):
        """Test that forced sources on masked difference image pixels are
        removed.
        """
        test_objects, pixels = self._makeRowOfTestObjects()
        afwImage.Mask.addMaskPlane("SAT_TEMPLATE")
        # Objects 1-3 are masked on the difference image. Object 4 is masked
        # only on the direct image, which does not affect the selection.
        masked = {1: ("diffim", "EDGE"), 2: ("diffim", "NO_DATA"), 3: ("diffim", "SAT_TEMPLATE"),
                  4: ("exposure", "BAD")}
        for objId, (imageName, plane) in masked.items():
            mask = getattr(self, imageName).mask
            mask[pixels[objId], afwImage.PARENT] |= mask.getPlaneBitMask(plane)

        dfs = DiaForcedSourceTask()
        dia_forced_sources = dfs.run(
            test_objects, None, self.exposure, self.diffim, IdGenerator())

        self.assertEqual(sorted(dia_forced_sources["diaObjectId"]), [0, 4])
        self.assertEqual(dfs.metadata["nRemovedBadFlaggedSources"], 3)
        self.assertEqual(len(dia_forced_sources.columns), self.expected_n_columns)
        self.assertFalse(any(column.startswith("base_PixelFlags") for column in dia_forced_sources.columns))

    def testPixelsWithoutData(self):
        """Test that pixels without data near an object do not change its flux.

        The difference image has zeros in these pixels.
        """
        test_objects, pixels = self._makeRowOfTestObjects()
        flux = 1000.0
        for pixel in pixels:
            star = self.diffim.psf.computeImage(lsst.geom.Point2D(pixel))
            self.diffim.image[star.getBBox()].array += flux*star.array
        # The holes begin 2 to 5 pixels from the centers of the objects 1 to 4.
        # At one pixel the center would be flagged.
        for i in range(1, 5):
            hole = lsst.geom.Box2I(pixels[i] + lsst.geom.Extent2I(i + 1, -20), lsst.geom.Extent2I(20, 41))
            self.diffim.image[hole].array[:] = 0
            self.diffim.mask[hole].array |= self.diffim.mask.getPlaneBitMask("NO_DATA")

        dia_forced_sources = DiaForcedSourceTask().run(
            test_objects, None, self.exposure, self.diffim, IdGenerator())

        self.assertEqual(sorted(dia_forced_sources["diaObjectId"]), [0, 1, 2, 3, 4])
        for name in ("psfFlux", "psfFluxErr"):
            self.assertTrue(np.isfinite(dia_forced_sources[name]).all())
        np.testing.assert_allclose(dia_forced_sources["psfFlux"], flux*self.calibration, rtol=1e-3)

    def testApCorr(self):
        """Test that each image's aperture correction is applied to its
        forced fluxes and errors.
        """
        test_objects, _ = self._makeRowOfTestObjects()

        config = DiaForcedSourceTask.ConfigClass()
        config.doApCorr = False
        dfs_uncorrected = DiaForcedSourceTask(config=config)
        uncorrected = dfs_uncorrected.run(
            test_objects, self.updatedTestIds, self.exposure, self.diffim, IdGenerator())

        diffimCorrection = 0.9
        directCorrection = 0.8
        self.diffim.info.setApCorrMap(make_ap_corr_map(self.diffim.getBBox(),
                                                       np.array([[diffimCorrection]])))
        self.exposure.info.setApCorrMap(make_ap_corr_map(self.exposure.getBBox(),
                                                         np.array([[directCorrection]])))
        dfs = DiaForcedSourceTask()
        corrected = dfs.run(test_objects, None, self.exposure, self.diffim, IdGenerator())

        self.assertEqual(len(corrected), 5)
        self.assertEqual(dfs.metadata["nRemovedBadFlaggedSources"], 0)
        self.assertEqual(len(corrected.columns), self.expected_n_columns)
        for column, correction in [("psfFlux", diffimCorrection), ("psfFluxErr", diffimCorrection),
                                   ("scienceFlux", directCorrection),
                                   ("scienceFluxErr", directCorrection)]:
            np.testing.assert_allclose(corrected[column].to_numpy(),
                                       correction*uncorrected[column].to_numpy(),
                                       rtol=1e-7, err_msg=column)

    def testUnknownBadFlag(self):
        """Test that a bad flag missing from the schema raises."""
        config = DiaForcedSourceTask.ConfigClass()
        config.badFlags = ["base_PixelFlags_flag_edgeCenter", "not_a_flag"]
        with self.assertRaisesRegex(ValueError, "not_a_flag"):
            DiaForcedSourceTask(config=config)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
