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

import contextlib
import tempfile
import unittest
from unittest.mock import patch, MagicMock, DEFAULT
import warnings

import numpy as np
import pandas as pd
import astropy.table as tb
import astropy.units as u

import lsst.afw.table as afwTable
import lsst.dax.apdb as daxApdb
from lsst.meas.base import DetectorVisitIdGeneratorConfig, IdGenerator
import lsst.pex.config as pexConfig
import lsst.pipe.base as pipeBase
import lsst.utils.tests
from lsst.pipe.base.testUtils import assertValidOutput

from lsst.ap.association import DiaPipelineTask
from lsst.ap.association.utils import getRegion
from lsst.pipe.tasks.schemaUtils import convertDataFrameToSdmSchema
from utils_tests import makeExposure, makeDiaObjects, makeDiaSources, makeDiaForcedSources, \
    makeSolarSystemSources


def _makeMockDataFrame():
    """Create a new mock of a DataFrame.

    Returns
    -------
    mock : `unittest.mock.Mock`
        A mock guaranteed to accept all operations used by `pandas.DataFrame`.
    """
    with warnings.catch_warnings():
        # spec triggers deprecation warnings on DataFrame, but will
        # automatically adapt to any removals.
        warnings.simplefilter("ignore", category=DeprecationWarning)
        return MagicMock(spec=pd.DataFrame())


def _makeMockTable():
    """Create a new mock of a Table.

    Returns
    -------
    mock : `unittest.mock.Mock`
        A mock guaranteed to accept all operations used by `astropy.table.Table`.
    """
    with warnings.catch_warnings():
        # spec triggers deprecation warnings on DataFrame, but will
        # automatically adapt to any removals.
        warnings.simplefilter("ignore", category=DeprecationWarning)
        return MagicMock(spec=tb.Table())


class TestDiaPipelineTask(unittest.TestCase):

    @classmethod
    def _makeDefaultConfig(cls, config_file, **kwargs):
        config = DiaPipelineTask.ConfigClass()
        config.apdb_config_url = config_file
        config.update(**kwargs)
        return config

    def setUp(self):
        # Create an instance of random generator with fixed seed.
        rng = np.random.default_rng(1234)
        self.rng = rng

        # schemas are persisted in both Gen 2 and Gen 3 butler as prototypical catalogs
        srcSchema = afwTable.SourceTable.makeMinimalSchema()
        srcSchema.addField("base_PixelFlags_flag", type="Flag")
        srcSchema.addField("base_PixelFlags_flag_offimage", type="Flag")
        self.srcSchema = afwTable.SourceCatalog(srcSchema)
        self.exposure = makeExposure(False, False)
        self.diffim = makeExposure(False, False)
        self.template = makeExposure(False, False)
        self.diaObjects = makeDiaObjects(20, self.exposure, rng)
        self.diaSources = makeDiaSources(
            100, self.diaObjects["diaObjectId"].to_numpy(), self.exposure, rng)
        self.diaForcedSources = makeDiaForcedSources(
            200, self.diaObjects["diaObjectId"].to_numpy(), self.exposure, rng)
        self.ssSources = makeSolarSystemSources(
            20, self.diaObjects["diaObjectId"].to_numpy(), self.exposure, rng)

        sqlite_file = tempfile.NamedTemporaryFile()
        self.addCleanup(sqlite_file.close)
        self.config_file = tempfile.NamedTemporaryFile()
        self.addCleanup(self.config_file.close)
        apdb_config = daxApdb.ApdbSql.init_database(db_url=f"sqlite:///{sqlite_file.name}")
        apdb_config.save(self.config_file.name)

    def testRun(self):
        """Test running while creating and packaging alerts.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=True, doReloadDiaObjects=False)

    def testRunWithSolarSystemAssociation(self):
        """Test running while creating and packaging alerts.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=True, doReloadDiaObjects=False)

    def testRunWithAlerts(self):
        """Test running while creating and packaging alerts.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=False, doReloadDiaObjects=False)

    def testRunWithoutAlertsOrSolarSystem(self):
        """Test running without creating and packaging alerts.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=False, doReloadDiaObjects=False)

    def testRunWithReload(self):
        """Test running with reloading DiaObjects.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=False, doReloadDiaObjects=True)

    def testRunWithReloadAndSolarSystem(self):
        """Test running with solar system association and reloading DiaObjects.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=True, doReloadDiaObjects=True)

    def testRunWithReloadAndAlerts(self):
        """Test running with reloading DiaObjects while creating and packaging alerts.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=False, doReloadDiaObjects=True)

    def testRunDisableDeprecatedDoRunForcedMeasurement(self):
        """Test running with forced sources disabled.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=False, doReloadDiaObjects=True,
                      doRunForcedMeasurement=False, subtasksToMock=["diaCalculation", ]
                      )

    def testRunWithReloadDiaSources(self):
        """Test running with reloading only the DiaSource history.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=False, doReloadDiaObjects=True,
                      doReloadDiaSources=True)

    def testRunWithReloadAllApdbCatalogs(self):
        """Test running with reloading the DiaSource history.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=False, doReloadDiaObjects=True,
                      doReloadAllApdbCatalogs=True)

    def testRunWithReloadAllApdbCatalogsAndAlerts(self):
        """Test reloading the DiaSource history while packaging alerts.
        """
        self._testRun(doPackageAlerts=True, doSolarSystemAssociation=False, doReloadDiaObjects=True,
                      doReloadAllApdbCatalogs=True)

    def testMissingMpcOrbitsSchema(self):
        """Test that packaging solar system alerts requires an mpc_orbits
        table schema.
        """
        with patch("lsst.ap.association.diaPipe.readMpcOrbitsSchema", return_value=None):
            config = self._makeDefaultConfig(config_file=self.config_file.name,
                                             doPackageAlerts=True, doSolarSystemAssociation=True)
            with self.assertRaisesRegex(ValueError, "mpc_orbits"):
                DiaPipelineTask(config=config)
            for doPackageAlerts, doSolarSystemAssociation in [(True, False), (False, True)]:
                config = self._makeDefaultConfig(config_file=self.config_file.name,
                                                 doPackageAlerts=doPackageAlerts,
                                                 doSolarSystemAssociation=doSolarSystemAssociation)
                task = DiaPipelineTask(config=config)
                self.assertIsNone(task.schema["mpc_orbits"])

    def testRunWithReloadAllApdbCatalogsOnly(self):
        """Test that reloading everything implies the DiaObject reload.
        """
        self._testRun(doPackageAlerts=False, doSolarSystemAssociation=False, doReloadDiaObjects=False,
                      doReloadAllApdbCatalogs=True)

    def _testRun(self, doPackageAlerts=False, doSolarSystemAssociation=False,
                 doReloadDiaObjects=False, doReloadDiaSources=False, doReloadAllApdbCatalogs=False,
                 subtasksToMock=None, **kwargs):
        """Test the normal workflow of each ap_pipe step.
        """
        config = self._makeDefaultConfig(
            config_file=self.config_file.name,
            doPackageAlerts=doPackageAlerts,
            doSolarSystemAssociation=doSolarSystemAssociation,
            doReloadDiaObjects=doReloadDiaObjects,
            doReloadDiaSources=doReloadDiaSources,
            doReloadAllApdbCatalogs=doReloadAllApdbCatalogs,
            **kwargs
        )
        # doReloadAllApdbCatalogs implies the DiaSource reload.
        reloadsDiaSources = doReloadDiaSources or doReloadAllApdbCatalogs
        task = DiaPipelineTask(config=config)
        # Set DataFrame index testing to always return False. Mocks return
        # true for this check otherwise.
        task.testDataFrameIndex = lambda x: False
        diaSrc = _makeMockDataFrame()
        ssObjects = _makeMockTable()

        # Each of these subtasks should be called once during diaPipe
        # execution. We use mocks here to check they are being executed
        # appropriately.
        if subtasksToMock is None:
            subtasksToMock = ["diaCalculation", "diaForcedSource", ]
        if doPackageAlerts:
            subtasksToMock.append("alertPackager")
        else:
            self.assertFalse(hasattr(task, "alertPackager"))

        if not doSolarSystemAssociation:
            self.assertFalse(hasattr(task, "solarSystemAssociator"))

        def concatMock(_data, **_kwargs):
            return _makeMockDataFrame()

        # Mock out the run() methods of these Tasks to ensure they
        # return data in the correct form.
        def solarSystemAssociator_run(unAssocDiaSources, solarSystemObjectTable, visitInfo,
                                      bbox, wcs):
            return lsst.pipe.base.Struct(nTotalSsObjects=42,
                                         nAssociatedSsObjects=30,
                                         ssoAssocDiaSources=_makeMockTable(),
                                         unAssocDiaSources=_makeMockTable(),
                                         associatedSsSources=_makeMockTable(),
                                         unassociatedSsObjects=_makeMockTable())

        def associator_run(table, diaObjects, schema=None):
            return lsst.pipe.base.Struct(nUpdatedDiaObjects=2, nUnassociatedDiaObjects=3,
                                         matchedDiaSources=_makeMockDataFrame(),
                                         unAssocDiaSources=_makeMockDataFrame())

        def loadObjects_run(region, preloadedDiaObjects):
            task.metadata['loadRefreshedDiaObjectsStartUtc'] = 1.234
            task.metadata['loadRefreshedDiaObjectsEndUtc'] = 5.678
            return self.diaObjects

        def loadSources_run(region, diaObjects, visitTime):
            task.metadata['loadRefreshedDiaSourcesStartUtc'] = 1.234
            task.metadata['loadRefreshedDiaSourcesEndUtc'] = 5.678
            return self.diaSources

        def loadForcedSources_run(region, diaObjects, visitTime):
            task.metadata['loadRefreshedDiaForcedSourcesStartUtc'] = 1.234
            task.metadata['loadRefreshedDiaForcedSourcesEndUtc'] = 5.678
            return self.diaForcedSources

        def updateObjectTableMock(diaObjects, diaSources):
            pass

        def _selectGoodDiaObjects(diaObjectCat, mergedDiaSourceHistory):
            return diaObjectCat.copy(deep=True)

        # apdb isn't a subtask, but still needs to be mocked out for correct
        # execution in the test environment.
        with patch.multiple(task, **{task: DEFAULT for task in subtasksToMock + ["apdb"]}), \
            patch('lsst.ap.association.diaPipe.pd.concat', side_effect=concatMock), \
            patch('lsst.ap.association.diaPipe.DiaPipelineTask.updateObjectTable',
                  side_effect=updateObjectTableMock), \
            patch('lsst.ap.association.diaPipe.DiaPipelineTask._selectGoodDiaObjects',
                  side_effect=_selectGoodDiaObjects), \
            patch('lsst.ap.association.diaPipe.DiaPipelineTask.loadRefreshedDiaObjects',
                  side_effect=loadObjects_run) as loadObjectsRun, \
            patch('lsst.ap.association.diaPipe.DiaPipelineTask.loadRefreshedDiaSources',
                  side_effect=loadSources_run) as loadSourcesRun, \
            patch('lsst.ap.association.diaPipe.DiaPipelineTask.loadRefreshedDiaForcedSources',
                  side_effect=loadForcedSources_run) as loadForcedSourcesRun, \
            patch('lsst.ap.association.association.AssociationTask.run',
                  side_effect=associator_run) as mainRun, \
            patch('lsst.pipe.tasks.ssoAssociation.SolarSystemAssociationTask.run',
                  side_effect=solarSystemAssociator_run) as ssRun:
            if doPackageAlerts:
                task.alertPackager.findMissingDiaSourceColumns.return_value = []

            result = task.run(diaSrc,
                              None,
                              self.diffim,
                              self.exposure,
                              self.template,
                              # `run` sees None when the preloaded
                              # connections have been removed.
                              preloadedDiaObjects=None if doReloadAllApdbCatalogs else self.diaObjects,
                              preloadedDiaSources=None if reloadsDiaSources else self.diaSources,
                              preloadedDiaForcedSources=(
                                  None if doReloadAllApdbCatalogs else self.diaForcedSources),
                              band="g",
                              idGenerator=IdGenerator(),
                              solarSystemObjectTable=ssObjects)
            for subtaskName in subtasksToMock:
                getattr(task, subtaskName).run.assert_called_once()
            assertValidOutput(task, result)
            # Exact type and contents of apdbMarker are undefined.
            self.assertIsInstance(result.apdbMarker, pexConfig.Config)
            meta = task.getFullMetadata()
            # Check that the expected metadata has been set.
            self.assertEqual(meta["diaPipe.numUpdatedDiaObjects"], 2)
            self.assertEqual(meta["diaPipe.numUnassociatedDiaObjects"], 3)
            # and that associators ran once or not at all.
            mainRun.assert_called_once()
            if doSolarSystemAssociation:
                ssRun.assert_called_once()
            else:
                ssRun.assert_not_called()
            # doReloadAllApdbCatalogs implies the DiaObject reload.
            if doReloadDiaObjects or doReloadAllApdbCatalogs:
                loadObjectsRun.assert_called_once()
            else:
                loadObjectsRun.assert_not_called()
            # These key names are shared with LoadDiaCatalogsTask so that both
            # tasks publish to the same Sasquatch topics.
            if reloadsDiaSources:
                loadSourcesRun.assert_called_once()
                self.assertGreater(meta["diaPipe.loadDiaSourcesDuration"], 0)
            else:
                loadSourcesRun.assert_not_called()
                self.assertEqual(meta["diaPipe.loadDiaSourcesDuration"], -1)
            if doReloadAllApdbCatalogs:
                loadForcedSourcesRun.assert_called_once()
                self.assertGreater(meta["diaPipe.loadDiaForcedSourcesDuration"], 0)
            else:
                loadForcedSourcesRun.assert_not_called()
                self.assertEqual(meta["diaPipe.loadDiaForcedSourcesDuration"], -1)

    def test_runRejectsIncompleteDiaSourceHistory(self):
        """Test that DiaSource history lacking columns that alerts require
        stops processing before anything is written to the APDB.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doPackageAlerts=True,
                                         doReloadDiaObjects=False,
                                         doReloadDiaSources=False)
        task = DiaPipelineTask(config=config)
        history = self.diaSources.drop(columns=["templateVersion", "mixedInstruments"])
        with patch.object(task, "apdb") as apdb, \
                self.assertRaisesRegex(ValueError, "before writing to the APDB.*: "
                                                   "templateVersion, mixedInstruments\\."):
            task.run(_makeMockDataFrame(),
                     None,
                     self.diffim,
                     self.exposure,
                     self.template,
                     preloadedDiaObjects=self.diaObjects,
                     preloadedDiaSources=history,
                     preloadedDiaForcedSources=self.diaForcedSources,
                     band="g",
                     idGenerator=IdGenerator(),
                     solarSystemObjectTable=_makeMockTable())
        apdb.store.assert_not_called()

    def test_reloadRemovesPreloadedConnections(self):
        """Test that reloading a catalog drops its preloaded connection.
        """
        preloaded = {"preloadedDiaObjects", "preloadedDiaSources", "preloadedDiaForcedSources"}

        for doReloadDiaSources, doReloadAllApdbCatalogs, expected in [
                (False, False, preloaded),
                (True, False, {"preloadedDiaObjects", "preloadedDiaForcedSources"}),
                (False, True, set()),
                (True, True, set()),
        ]:
            with self.subTest(doReloadDiaSources=doReloadDiaSources,
                              doReloadAllApdbCatalogs=doReloadAllApdbCatalogs):
                config = self._makeDefaultConfig(config_file=self.config_file.name,
                                                 doReloadDiaSources=doReloadDiaSources,
                                                 doReloadAllApdbCatalogs=doReloadAllApdbCatalogs)
                connections = config.connections.ConnectionsClass(config=config)
                self.assertEqual(preloaded & set(connections.inputs), expected)

    def test_reloadDiaSourcesCompletesHistory(self):
        """Test that DiaObjects are summarized using DiaSources that were added
        to the APDB after the preload.
        """
        diaObjectIds = self.diaObjects["diaObjectId"].to_numpy()
        nObjects = len(diaObjectIds)
        nPreloaded = len(self.diaSources)
        visitTime = self.exposure.visitInfo.date.toAstropy()
        recentSources = makeDiaSources(nObjects, diaObjectIds, self.exposure, self.rng,
                                       startId=1 + nPreloaded)
        newSources = makeDiaSources(nObjects, diaObjectIds, self.exposure, self.rng,
                                    startId=1 + nPreloaded + nObjects).reset_index(drop=True)
        newSources[["ra", "dec"]] = self.diaObjects[["ra", "dec"]].to_numpy()
        newSources["diaObjectId"] = 0
        apdb = daxApdb.Apdb.from_uri(self.config_file.name)
        apdb.store(visitTime - 1*u.day, self.diaObjects, self.diaSources)
        apdb.store(visitTime - 30*u.second, self.diaObjects, recentSources)

        for doReloadDiaSources, nExpected in [(False, nPreloaded//nObjects + 1),
                                              (True, nPreloaded//nObjects + 2)]:
            with self.subTest(doReloadDiaSources=doReloadDiaSources):
                config = self._makeDefaultConfig(config_file=self.config_file.name,
                                                 doPackageAlerts=False,
                                                 doSolarSystemAssociation=False,
                                                 doRunForcedMeasurement=False,
                                                 doReloadDiaSources=doReloadDiaSources)
                task = DiaPipelineTask(config=config)
                with patch.object(task.apdb, "store"):
                    result = task.run(newSources.copy(),
                                      None,
                                      self.diffim,
                                      self.exposure,
                                      self.template,
                                      preloadedDiaObjects=self.diaObjects.copy(),
                                      preloadedDiaSources=self.diaSources.copy(),
                                      preloadedDiaForcedSources=self.diaForcedSources.copy(),
                                      band="g",
                                      idGenerator=IdGenerator())
                self.assertEqual(set(result.diaObjects.index), set(diaObjectIds))
                self.assertEqual(set(result.diaObjects["nDiaSources"]), {nExpected})

    def test_runQuantumOmitsRemovedPreloadedInputs(self):
        """Test that runQuantum passes only the preloaded inputs it has.

        `run` defaults the preloaded catalogs to `None`, so runQuantum passes
        just the connections that survived, and must leave the loaded catalogs
        alone when they are present.
        """
        preloaded = ["preloadedDiaObjects", "preloadedDiaSources", "preloadedDiaForcedSources"]
        loaded = {"preloadedDiaObjects": self.diaObjects,
                  "preloadedDiaSources": self.diaSources,
                  "preloadedDiaForcedSources": self.diaForcedSources}

        def runQuantumKwargs(doReloadAllApdbCatalogs):
            config = self._makeDefaultConfig(config_file=self.config_file.name,
                                             doReloadDiaSources=False,
                                             doReloadAllApdbCatalogs=doReloadAllApdbCatalogs)
            task = DiaPipelineTask(config=config)
            # The quantum only carries the connections that survived.
            inputs = {"diaSourceTable": _makeMockDataFrame(),
                      "diffIm": self.diffim,
                      "exposure": self.exposure,
                      "template": self.template,
                      "solarSystemObjectTable": _makeMockTable()}
            if not doReloadAllApdbCatalogs:
                inputs.update(loaded)
            butlerQC = MagicMock()
            butlerQC.get.return_value = inputs
            with patch.object(DetectorVisitIdGeneratorConfig, "apply", return_value=IdGenerator()), \
                    patch.object(DiaPipelineTask, "run") as mockRun:
                task.runQuantum(butlerQC, MagicMock(), MagicMock())
            return mockRun.call_args.kwargs

        kwargs = runQuantumKwargs(True)
        for name in preloaded:
            self.assertNotIn(name, kwargs, msg=f"{name} should be left to the default")

        kwargs = runQuantumKwargs(False)
        for name in preloaded:
            self.assertIs(kwargs[name], loaded[name], msg=f"{name} should be the loaded catalog")

    def test_connectionsImageType(self):
        """Test that input_image_type sets the storage class of each image.
        """
        expected = {"legacy": {"diffIm": "ExposureF", "exposure": "ExposureF", "template": "ExposureF"},
                    "future": {"diffIm": "DifferenceImage", "exposure": "VisitImage",
                               "template": "DifferenceImage"}}
        for image_type, storageClasses in expected.items():
            with self.subTest(image_type=image_type):
                config = self._makeDefaultConfig(config_file=self.config_file.name,
                                                 input_image_type=image_type)
                connections = config.connections.ConnectionsClass(config=config)
                for name, storageClass in storageClasses.items():
                    self.assertEqual(getattr(connections, name).storageClass, storageClass)

    def test_runQuantumFutureImages(self):
        """Test that runQuantum passes run() the legacy form of each
        future-mode image.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name, input_image_type="future")
        task = DiaPipelineTask(config=config)
        legacy = {"diffIm": self.diffim, "exposure": self.exposure, "template": self.template}
        inputs = {"diaSourceTable": _makeMockDataFrame(),
                  "solarSystemObjectTable": _makeMockTable(),
                  "preloadedDiaObjects": self.diaObjects,
                  "preloadedDiaSources": self.diaSources,
                  "preloadedDiaForcedSources": self.diaForcedSources}
        for name, image in legacy.items():
            inputs[name] = MagicMock()
            inputs[name].to_legacy.return_value = image
        butlerQC = MagicMock()
        butlerQC.get.return_value = inputs
        with patch.object(DetectorVisitIdGeneratorConfig, "apply", return_value=IdGenerator()), \
                patch.object(DiaPipelineTask, "run") as mockRun:
            task.runQuantum(butlerQC, MagicMock(), MagicMock())
        for name, image in legacy.items():
            self.assertIs(mockRun.call_args.kwargs[name], image)

    def test_runRequiresBandAndIdGenerator(self):
        """Test that `run` rejects the `None` defaults on required arguments.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name)
        task = DiaPipelineTask(config=config)
        kwargs = {"diaSourceTable": _makeMockDataFrame(),
                  "legacySolarSystemTable": None,
                  "diffIm": self.diffim,
                  "exposure": self.exposure,
                  "template": self.template,
                  "band": "g",
                  "idGenerator": IdGenerator()}

        with self.assertRaisesRegex(ValueError, "band"):
            task.run(**(kwargs | {"band": None}))
        with self.assertRaisesRegex(ValueError, "idGenerator"):
            task.run(**(kwargs | {"idGenerator": None}))

    def test_loadRefreshedDiaObjectsNoPreloaded(self):
        """Test reloading DiaObjects when no preloaded catalog is available.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doReloadAllApdbCatalogs=True)
        task = DiaPipelineTask(config=config)
        task.apdb.store(self.exposure.visitInfo.date.toAstropy() - 30*u.day,
                        self.diaObjects,
                        self.diaSources,
                        self.diaForcedSources)

        diaObjects = task.loadRefreshedDiaObjects(getRegion(self.exposure))

        self.assertEqual(len(diaObjects), len(self.diaObjects))
        self.assertEqual(diaObjects.index.name, "diaObjectId")

    def test_loadRefreshedDiaSources(self):
        """Test that the DiaSource history is reloaded from the APDB.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doReloadAllApdbCatalogs=True)
        task = DiaPipelineTask(config=config)
        visitTime = self.exposure.visitInfo.date.toAstropy()
        # Store the history as though it were observed a month earlier.
        task.apdb.store(visitTime - 30*u.day,
                        self.diaObjects,
                        self.diaSources,
                        self.diaForcedSources)

        region = getRegion(self.exposure)
        diaSources = task.loadRefreshedDiaSources(region, self.diaObjects, visitTime)
        diaForcedSources = task.loadRefreshedDiaForcedSources(region, self.diaObjects, visitTime)

        self.assertEqual(len(diaSources), len(self.diaSources))
        self.assertEqual(len(diaForcedSources), len(self.diaForcedSources))
        self.assertEqual(list(diaSources.index.names), ["diaObjectId", "band", "diaSourceId"])
        self.assertEqual(list(diaForcedSources.index.names), ["diaObjectId", "diaForcedSourceId"])
        self.assertFalse(diaSources.index.has_duplicates)
        self.assertFalse(diaForcedSources.index.has_duplicates)

    def test_loadRefreshedDiaSourcesNoDiaObjects(self):
        """Test reloading the history when no DiaObjects are in range.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doReloadAllApdbCatalogs=True)
        task = DiaPipelineTask(config=config)
        emptyDiaObjects = self.diaObjects.iloc[:0]
        region = getRegion(self.exposure)
        visitTime = self.exposure.visitInfo.date.toAstropy()

        diaSources = task.loadRefreshedDiaSources(region, emptyDiaObjects, visitTime)
        diaForcedSources = task.loadRefreshedDiaForcedSources(region, emptyDiaObjects, visitTime)

        self.assertTrue(diaSources.empty)
        self.assertTrue(diaForcedSources.empty)

    def test_tooManyDiaObjectsError(self):
        maxNewDiaObjects = 100

        nDiaSources = maxNewDiaObjects + 1
        diaSources = makeDiaSources(nDiaSources, np.zeros(nDiaSources), self.exposure, self.rng)

        def runAndTestWithContextManager(threshold):
            config = self._makeDefaultConfig(config_file=self.config_file.name,
                                             doSolarSystemAssociation=False,
                                             filterUnAssociatedSources=False,
                                             maxNewDiaObjects=threshold,
                                             )
            task = DiaPipelineTask(config=config)
            contextManager = self.assertRaises(pipeBase.AlgorithmError) if nDiaSources > threshold > 0 \
                else contextlib.nullcontext()
            with contextManager:
                task.associateDiaSources(
                    diaSources,
                    None,
                    self.exposure,
                    self.diaObjects,
                )
        # Test cases at, above, and below the threshold as well as at 0.
        runAndTestWithContextManager(0)
        runAndTestWithContextManager(maxNewDiaObjects - 1)
        runAndTestWithContextManager(maxNewDiaObjects)
        runAndTestWithContextManager(maxNewDiaObjects + 1)

    def test_createDiaObjects(self):
        """Test that creating new DiaObjects works as expected.
        """
        nSources = 5
        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False)
        task = DiaPipelineTask(config=config)
        diaSources = pd.DataFrame(data=[
            {"ra": 0.04*idx, "dec": 0.04*idx,
             "diaSourceId": idx + 1 + nSources, "diaObjectId": 0,
             "ssObjectId": 0}
            for idx in range(nSources)])

        result = task.createNewDiaObjects(convertDataFrameToSdmSchema(task.schema, diaSources, "DiaSource",
                                                                      skipIndex=True),
                                          pixelScale=0.2)
        self.assertEqual(nSources, len(result.newDiaObjects))
        self.assertTrue(np.all(np.equal(
            result.diaSources["diaObjectId"].to_numpy(),
            result.diaSources["diaSourceId"].to_numpy())))
        self.assertTrue(np.all(np.equal(
            result.newDiaObjects["diaObjectId"].to_numpy(),
            result.diaSources["diaSourceId"].to_numpy())))

    def test_purgeDiaObjects(self):
        """Remove diaOjects that are outside an image's bounding box.
        """

        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False)
        task = DiaPipelineTask(config=config)
        exposure = makeExposure(False, False)
        nObj0 = 20

        # Create diaObjects
        diaObjects = makeDiaObjects(nObj0, exposure, self.rng)
        # Shrink the bounding box so that some of the diaObjects will be outside
        bbox = exposure.getBBox()
        size = np.minimum(bbox.getHeight(), bbox.getWidth())
        bbox.grow(-size//4)
        exposureCut = exposure[bbox]
        sizeCut = np.minimum(bbox.getHeight(), bbox.getWidth())
        buffer = 10
        bbox.grow(buffer)

        def check_diaObjects(bbox, wcs, diaObjects):
            raVals = diaObjects.ra.to_numpy()
            decVals = diaObjects.dec.to_numpy()
            xVals, yVals = wcs.skyToPixelArray(raVals, decVals, degrees=True)
            selector = bbox.contains(xVals, yVals)
            return selector

        selector0 = check_diaObjects(bbox, exposureCut.getWcs(), diaObjects)
        nIn0 = np.count_nonzero(selector0)
        nOut0 = np.count_nonzero(~selector0)
        self.assertEqual(nObj0, nIn0 + nOut0)

        # Add an ID that is not in the diaObject table. It should not get removed.
        diaObjectIds0 = diaObjects["diaObjectId"].copy(deep=True)
        diaObjectIds0[max(diaObjectIds0.index) + 1] = 999
        diaObjects1, objIds = task.purgeDiaObjects(exposureCut.getBBox(), exposureCut.getWcs(), diaObjects,
                                                   diaObjectIds=diaObjectIds0, buffer=buffer)
        diaObjectIds1 = diaObjects1["diaObjectId"]
        # Verify that the bounding box was not changed
        sizeCheck = np.minimum(exposureCut.getBBox().getHeight(), exposureCut.getBBox().getWidth())
        self.assertEqual(sizeCut, sizeCheck)
        selector1 = check_diaObjects(bbox, exposureCut.getWcs(), diaObjects1)
        nIn1 = np.count_nonzero(selector1)
        nOut1 = np.count_nonzero(~selector1)
        nObj1 = len(diaObjects1)
        self.assertEqual(nObj1, nIn0)
        # Verify that not all diaObjects were removed
        self.assertGreater(nObj1, 0)
        # Check that some diaObjects were removed
        self.assertLess(nObj1, nObj0)
        # Verify that no objects outside the bounding box remain
        self.assertEqual(nOut1, 0)
        # Verify that no objects inside the bounding box were removed
        self.assertEqual(nIn1, nIn0)
        # The length of the updated object IDs should equal the number of objects
        # plus one, since we added an extra ID.
        self.assertEqual(nObj1 + 1, len(objIds))
        # All of the object IDs extracted from the catalog should be in the pruned object IDs
        self.assertTrue(set(objIds).issuperset(diaObjectIds1))
        # The pruned object IDs should contain entries that are not in the catalog
        self.assertFalse(set(diaObjectIds1).issuperset(objIds))
        # Some IDs should have been removed
        self.assertLess(len(objIds), len(diaObjectIds0))

    def test_filterDiaObjects(self):
        """Unassociated diaSources that are filtered should have good reliability and SNR.
        Glint trail sources should also be filtered out.
        """

        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doPackageAlerts=False,
                                         filterUnAssociatedSources=True)

        configBadFilter = self._makeDefaultConfig(config_file=self.config_file.name,
                                                  doPackageAlerts=False,
                                                  filterUnAssociatedSources=True,
                                                  newObjectFluxField="notAFlux")
        configBadFlag = self._makeDefaultConfig(config_file=self.config_file.name,
                                                doPackageAlerts=False,
                                                filterUnAssociatedSources=True,
                                                newObjectBadFlags=("junkSource", "notUsed"))
        with self.assertRaises(pipeBase.InvalidQuantumError):
            DiaPipelineTask(config=configBadFilter)
        with self.assertRaises(pipeBase.InvalidQuantumError):
            DiaPipelineTask(config=configBadFlag)
        task = DiaPipelineTask(config=config)
        nUnassociatedDiaSources = 234

        # Create diaSources
        diaSources = makeDiaSources(nUnassociatedDiaSources,
                                    np.zeros(nUnassociatedDiaSources),
                                    self.exposure,
                                    self.rng,
                                    flagList=task.config.newObjectBadFlags)
        reliability = self.rng.random(nUnassociatedDiaSources)
        flux = (self.rng.random(nUnassociatedDiaSources)**2)*100
        fluxErr = np.sqrt(flux)
        glint_trail = np.zeros(nUnassociatedDiaSources, dtype=bool)
        glint_trail[12:16] = True  # add 4 glint trail sources
        diaSources["reliability"] = reliability
        diaSources["reliabilityVersion"] = '99.42'
        diaSources[config.newObjectFluxField] = flux
        diaSources[config.newObjectFluxField + "Err"] = fluxErr
        diaSources["glint_trail"] = glint_trail
        badFlagName = task.config.newObjectBadFlags[0]
        badFlags = np.zeros(nUnassociatedDiaSources, dtype=bool)
        nBadFlags = 20
        badFlags[0:nBadFlags] = True
        diaSources[badFlagName] = badFlags

        def runAndCheckFilter(diaSources, snrThreshold=None, lowReliabilitySnrThreshold=None,
                              reliabilityThreshold=None, lowSnrReliabilityThreshold=None,
                              badFlags=None,
                              ):

            filterResults = task.filterSources(
                diaSources.copy(deep=True),
                pixelScale=0.2,
                snrThreshold=snrThreshold,
                lowReliabilitySnrThreshold=lowReliabilitySnrThreshold,
                reliabilityThreshold=reliabilityThreshold,
                lowSnrReliabilityThreshold=lowSnrReliabilityThreshold,
                badFlags=badFlags,
            )
            self.assertEqual(len(filterResults.goodSources) + len(filterResults.badSources),
                             nUnassociatedDiaSources)
            goodFlux = filterResults.goodSources[config.newObjectFluxField]
            goodFluxErr = filterResults.goodSources[config.newObjectFluxField + "Err"]
            goodSnr = np.array(goodFlux/goodFluxErr)
            self.assertTrue(np.all(goodSnr > snrThreshold))
            goodReliability = np.array(filterResults.goodSources["reliability"])
            self.assertTrue(np.all(goodReliability > reliabilityThreshold))
            goodLowSnrFlag = goodSnr < lowReliabilitySnrThreshold
            lowSnrReliability = goodReliability[goodLowSnrFlag]
            self.assertTrue(np.all(lowSnrReliability > lowSnrReliabilityThreshold))
            glintTrailSources = np.array(filterResults.goodSources["glint_trail"])
            self.assertTrue(not any(glintTrailSources))

        # No sources should be removed if the thresholds are turned off
        runAndCheckFilter(diaSources,
                          snrThreshold=0, lowReliabilitySnrThreshold=0,
                          reliabilityThreshold=0, lowSnrReliabilityThreshold=0)
        runAndCheckFilter(diaSources,
                          snrThreshold=0, lowReliabilitySnrThreshold=0,
                          reliabilityThreshold=0, lowSnrReliabilityThreshold=0,
                          badFlags=[badFlagName])
        runAndCheckFilter(diaSources,
                          snrThreshold=2, lowReliabilitySnrThreshold=8,
                          reliabilityThreshold=0, lowSnrReliabilityThreshold=0)
        runAndCheckFilter(diaSources,
                          snrThreshold=2, lowReliabilitySnrThreshold=8,
                          reliabilityThreshold=0, lowSnrReliabilityThreshold=0.5)
        runAndCheckFilter(diaSources,
                          snrThreshold=0, lowReliabilitySnrThreshold=0,
                          reliabilityThreshold=0.1, lowSnrReliabilityThreshold=0.5)
        runAndCheckFilter(diaSources,
                          snrThreshold=2, lowReliabilitySnrThreshold=8,
                          reliabilityThreshold=0.1, lowSnrReliabilityThreshold=0.5)
        runAndCheckFilter(diaSources,
                          snrThreshold=2, lowReliabilitySnrThreshold=8,
                          reliabilityThreshold=0.1, lowSnrReliabilityThreshold=0.5,
                          badFlags=[badFlagName])

    def test_createDiaObjectsTrails(self):
        """Test that accepted trails make new diaObjects at any reliability.
        """
        nSources = 7
        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False,
                                         filterUnAssociatedSources=True,
                                         newObjectReliabilityThreshold=0.1,
                                         newObjectLowReliabilitySnrThreshold=20,
                                         newObjectLowSnrReliabilityThreshold=0.5)
        task = DiaPipelineTask(config=config)
        diaSources = makeDiaSources(nSources, np.zeros(nSources), self.exposure, self.rng,
                                    flagList=list(config.newObjectBadFlags))
        diaSources["apFlux"] = 100.
        diaSources["apFluxErr"] = 10.
        # Sources with low reliability: no trail, too short, a rejected fit, a
        # glint, and two trails. The last source is a short reliable trail.
        diaSources["reliability"] = [0.01]*6 + [0.9]
        pixelScale = 0.25
        diaSources["trailLength"] = np.array([np.nan, 9.5, 25., 25., 10., 50., 2.5])*pixelScale
        diaSources["trail_flag"] = np.arange(nSources) == 2
        diaSources["glint_trail"] = np.arange(nSources) == 3
        diaSources["psfFlux"] = 100.
        diaSources["templateFlux"] = [0., 0., 0., 0., 20., 0., 1000.]
        ids = diaSources["diaSourceId"].to_numpy()
        diaSources = convertDataFrameToSdmSchema(task.schema, diaSources, "DiaSource", skipIndex=True)

        result = task.createNewDiaObjects(diaSources.copy(deep=True), pixelScale)
        np.testing.assert_array_equal(result.newDiaObjects["diaObjectId"], ids[4:])
        np.testing.assert_array_equal(result.diaSources["diaObjectId"], ids[4:])
        np.testing.assert_array_equal(result.marginalDiaSources["diaSourceId"], ids[:4])

        # A long source on bright template flux is not exempt, nor is one with
        # no template measurement.
        for templateFlux in (30., np.nan):
            bright = diaSources.copy(deep=True)
            bright.loc[bright["diaSourceId"] == ids[5], "templateFlux"] = templateFlux
            result = task.createNewDiaObjects(bright, pixelScale)
            np.testing.assert_array_equal(result.newDiaObjects["diaObjectId"], ids[[4, 6]])

        config.newObjectMinExemptTrailLength = None
        task = DiaPipelineTask(config=config)
        result = task.createNewDiaObjects(diaSources.copy(deep=True), pixelScale)
        np.testing.assert_array_equal(result.newDiaObjects["diaObjectId"], ids[6:])

    def testRunWithForcedMeasurement(self):
        """Test running association with forced photometry."""

        reliabilityThreshold = 0.5
        trailLengthThreshold = 1.0
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doPackageAlerts=False,
                                         forcedReliabilityThreshold=reliabilityThreshold,
                                         forcedTrailLengthThreshold=trailLengthThreshold)
        task = DiaPipelineTask(config=config)
        nDeepObjects = 20
        nShallowObjects = 20
        nGoodDiaSourcesDeep = 100
        nGoodDiaSourcesShallow = nShallowObjects
        nGoodDiaSources = nGoodDiaSourcesDeep + nGoodDiaSourcesShallow
        nBadDiaSources = 200

        # Create diaObjects
        diaObjectsDeep = makeDiaObjects(nDeepObjects, self.exposure, self.rng, startId=1)
        diaObjectsShallow = makeDiaObjects(nShallowObjects, self.exposure, self.rng, startId=1 + nDeepObjects)
        diaObjects = task.mergeCatalogs(diaObjectsDeep, diaObjectsShallow, tableName="DiaObject")

        diaSourcesGoodDeep = makeDiaSources(nGoodDiaSourcesDeep, diaObjectsDeep["diaObjectId"].to_numpy(),
                                            self.exposure, self.rng, startId=1,
                                            flagList=config.forcedBadFlags)
        diaSourcesGoodShallow = makeDiaSources(nGoodDiaSourcesShallow,
                                               diaObjectsShallow["diaObjectId"].to_numpy(),
                                               self.exposure, self.rng, startId=1 + nGoodDiaSourcesDeep,
                                               flagList=config.forcedBadFlags)

        diaSourcesGoodDeep = convertDataFrameToSdmSchema(task.schema, diaSourcesGoodDeep,
                                                         tableName="DiaSource", skipIndex=True)
        diaSourcesGood = task.mergeCatalogs(diaSourcesGoodDeep, diaSourcesGoodShallow, tableName="DiaSource")

        diaSourcesBad = makeDiaSources(nBadDiaSources, diaObjects["diaObjectId"].to_numpy(), self.exposure,
                                       self.rng, randomizeObjects=True, startId=1 + nGoodDiaSources,
                                       flagList=config.forcedBadFlags)
        diaSourcesGood['reliability'] = (self.rng.random(nGoodDiaSources)*(1 - reliabilityThreshold)
                                         + reliabilityThreshold)
        diaSourcesGood['reliabilityVersion'] = '99.42'
        diaSourcesGood['trailLength'] = self.rng.random(nGoodDiaSources)*trailLengthThreshold
        diaSourcesBad = convertDataFrameToSdmSchema(task.schema, diaSourcesBad,
                                                    tableName="DiaSource", skipIndex=True)

        # Set some "bad" diaSources to have bad reliability, some good
        diaSourcesBad['reliability'] = self.rng.random(nBadDiaSources)
        diaSourcesBad['reliabilityVersion'] = '99.42'
        # Set some "bad" diaSources to have too long trail lengths, some acceptible
        diaSourcesBad['trailLength'] = self.rng.random(nBadDiaSources)*trailLengthThreshold + 0.5
        missingBadFlags = ((diaSourcesBad['reliability'] > reliabilityThreshold)
                           & (diaSourcesBad['trailLength'] < trailLengthThreshold)
                           )
        for badFlag in config.forcedBadFlags:
            # Set a fraction of the bad diaSources to have each flag, assigned randomly
            diaSourcesBad[badFlag] = self.rng.random(nBadDiaSources) > 0.8
            missingBadFlags &= ~diaSourcesBad[badFlag]
        # Catch any "bad" diaSources that have not yet been flagged
        if np.any(missingBadFlags):
            diaSourcesBad[badFlag] |= missingBadFlags
        diaObjectsForcedGoodOnly = task._selectGoodDiaObjects(diaObjects, diaSourcesGood)
        diaObjectsForcedBadOnly = task._selectGoodDiaObjects(diaObjects, diaSourcesBad)
        # None of the diaObjects should be selected if only given the bad diaSources
        self.assertTrue(diaObjectsForcedBadOnly.empty)

        diaSources = task.mergeCatalogs(diaSourcesGood, diaSourcesBad, tableName="DiaSource")
        diaObjectsForced = task._selectGoodDiaObjects(diaObjects, diaSources)
        # The number of diaObjects selected should be the same regardless of
        # whether the bad diaSources are included
        self.assertEqual(len(diaObjectsForced), len(diaObjectsForcedGoodOnly))
        # All of the deep diaObjects should be selected, and none of the shallow
        self.assertEqual(len(diaObjectsForced), nDeepObjects)
        fSrc = task.runForcedMeasurement(diaObjectsForced, diaObjectsForced, self.exposure, self.exposure,
                                         IdGenerator())
        self.assertEqual(set(fSrc['diaObjectId']), set(diaObjectsDeep['diaObjectId']))

    def test_selectGoodObjects(self):
        """Test the diaObject selection funtion used for forced photometry.
        """
        reliabilityThreshold = 0.5
        trailLengthThreshold = 1.0
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doPackageAlerts=False,
                                         forcedReliabilityThreshold=reliabilityThreshold,
                                         forcedTrailLengthThreshold=trailLengthThreshold)
        task = DiaPipelineTask(config=config)
        nObjects = 20
        nDiaSources = 100

        # Create diaObjects
        diaObjects = makeDiaObjects(nObjects, self.exposure, self.rng, startId=1)

        diaSources = makeDiaSources(nDiaSources, diaObjects["diaObjectId"].to_numpy(),
                                    self.exposure, self.rng, startId=1,
                                    flagList=config.forcedBadFlags)
        # Since flagList is not specified, the columns will be missing, and added and filled with NaNs
        # when put through convertDataFrameToSdmSchema.
        diaSourcesMissingColumns = makeDiaSources(nDiaSources, diaObjects["diaObjectId"].to_numpy(),
                                                  self.exposure, self.rng, startId=1 + nDiaSources)
        # Should raise an error if run before adding the required columns
        with self.assertRaises(RuntimeError):
            task._selectGoodDiaObjects(diaObjects, diaSources)

        diaSources['reliability'] = (self.rng.random(nDiaSources)*(1 - reliabilityThreshold)
                                     + reliabilityThreshold)
        diaSources['reliabilityVersion'] = '99.42'
        diaSources['trailLength'] = self.rng.random(nDiaSources)*trailLengthThreshold

        diaSourcesMissingColumns['reliability'] = (self.rng.random(nDiaSources)*(1 - reliabilityThreshold)
                                                   + reliabilityThreshold)
        diaSourcesMissingColumns['trailLength'] = self.rng.random(nDiaSources)*trailLengthThreshold

        diaSourcesNotMatched = makeDiaSources(nDiaSources, diaObjects["diaObjectId"].to_numpy() + 999,
                                              self.exposure, self.rng, startId=1)

        diaSourcesNotMatched['reliability'] = (self.rng.random(nDiaSources)*(1 - reliabilityThreshold)
                                               + reliabilityThreshold)
        diaSourcesNotMatched['reliabilityVersion'] = '99.42'
        diaSourcesNotMatched['trailLength'] = self.rng.random(nDiaSources)*trailLengthThreshold

        diaSources = convertDataFrameToSdmSchema(task.schema, diaSources,
                                                 tableName="DiaSource", skipIndex=True)
        diaSourcesMissingColumns = convertDataFrameToSdmSchema(task.schema, diaSourcesMissingColumns,
                                                               tableName="DiaSource", skipIndex=True)
        diaSourcesNotMatched = convertDataFrameToSdmSchema(task.schema, diaSourcesNotMatched,
                                                           tableName="DiaSource", skipIndex=True)

        # Run the method with missing flags
        diaObjectsSelected = task._selectGoodDiaObjects(diaObjects, diaSources)
        diaObjectsBadSelection = task._selectGoodDiaObjects(diaObjects, diaSourcesNotMatched)
        diaObjectsNaNSelection = task._selectGoodDiaObjects(diaObjects, diaSourcesMissingColumns)
        # The matched catalog of good diaSources should not drop any diaObjects
        self.assertTrue(diaObjects.equals(diaObjectsSelected))
        # The mis-matched catalog of good diaSources should drop every diaObject
        self.assertTrue(diaObjectsBadSelection.empty)
        # All diaObjects should be dropped for the diaSource catalog that has all NaN values for the flags
        self.assertTrue(diaObjectsNaNSelection.empty)

        # A diaSource without a trail length is not trailed.
        diaSourcesNoTrail = diaSources.copy()
        diaSourcesNoTrail["trailLength"] = np.nan
        self.assertTrue(diaObjects.equals(task._selectGoodDiaObjects(diaObjects, diaSourcesNoTrail)))
        diaSourcesNoTrail["trailLength"] = diaSourcesNoTrail["trailLength"].astype("Float64")
        diaSourcesNoTrail["trailLength"] = pd.NA
        self.assertTrue(diaObjects.equals(task._selectGoodDiaObjects(diaObjects, diaSourcesNoTrail)))
        diaSourcesLongTrail = diaSources.copy()
        diaSourcesLongTrail["trailLength"] = 2*trailLengthThreshold
        self.assertTrue(task._selectGoodDiaObjects(diaObjects, diaSourcesLongTrail).empty)

    def test_selectGoodObjectsWithWrongFlags(self):
        """Test the diaObject selection funtion used for forced photometry.
        """
        reliabilityThreshold = 0.5
        trailLengthThreshold = 1.0
        config = self._makeDefaultConfig(config_file=self.config_file.name,
                                         doPackageAlerts=False,
                                         forcedReliabilityThreshold=reliabilityThreshold,
                                         forcedTrailLengthThreshold=trailLengthThreshold,
                                         forcedBadFlags=['foo', 'bar'])
        task = DiaPipelineTask(config=config)
        nObjects = 20
        nDiaSources = 100

        # Create diaObjects
        diaObjects = makeDiaObjects(nObjects, self.exposure, self.rng, startId=1)

        diaSources = makeDiaSources(nDiaSources, diaObjects["diaObjectId"].to_numpy(),
                                    self.exposure, self.rng, startId=1)

        diaSources['reliability'] = (self.rng.random(nDiaSources)*(1 - reliabilityThreshold)
                                     + reliabilityThreshold)
        diaSources['reliabilityVersion'] = '99.42'
        diaSources['trailLength'] = self.rng.random(nDiaSources)*trailLengthThreshold

        diaSourcesNotMatched = makeDiaSources(nDiaSources, diaObjects["diaObjectId"].to_numpy() + 999,
                                              self.exposure, self.rng, startId=1)

        diaSourcesNotMatched['reliability'] = (self.rng.random(nDiaSources)*(1 - reliabilityThreshold)
                                               + reliabilityThreshold)
        diaSourcesNotMatched['reliabilityVersion'] = '99.42'
        diaSourcesNotMatched['trailLength'] = self.rng.random(nDiaSources)*trailLengthThreshold

        diaSources = convertDataFrameToSdmSchema(task.schema, diaSources,
                                                 tableName="DiaSource", skipIndex=True)
        diaSourcesNotMatched = convertDataFrameToSdmSchema(task.schema, diaSourcesNotMatched,
                                                           tableName="DiaSource", skipIndex=True)

        # Verify that the flags are in fact missing
        for flag in config.forcedBadFlags:
            self.assertNotIn(flag, diaSources.columns)
        # Run the method with missing flags
        diaObjectsSelected = task._selectGoodDiaObjects(diaObjects, diaSources)
        diaObjectsBadSelection = task._selectGoodDiaObjects(diaObjects, diaSourcesNotMatched)
        # The matched catalog of good diaSources should not drop any diaObjects
        self.assertTrue(diaObjects.equals(diaObjectsSelected))
        # The mis-matched catalog of good diaSources should drop every diaObject
        self.assertTrue(diaObjectsBadSelection.empty)

    def test_mergeEmptyCatalog(self):
        """Test that a catalog is unchanged if it is merged with an empty
        catalog.
        """
        diaSourcesBase = self.diaSources

        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False)
        task = DiaPipelineTask(config=config)
        # Include some but not all columns that should be in diaSourcesBase, and some that are mis-matched
        diaSourcesEmpty = pd.DataFrame(columns=["ra", "dec", "foo"])
        diaSourcesTest = task.mergeCatalogs(diaSourcesBase, diaSourcesEmpty, tableName="DiaSource")
        self.assertTrue(diaSourcesBase.equals(diaSourcesTest))

    def test_mergeCatalogs(self):
        """Test that a merged catalog is concatenated correctly.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False)
        task = DiaPipelineTask(config=config)

        diaSourcesBase = convertDataFrameToSdmSchema(task.schema, self.diaSources, "DiaSource",
                                                     skipIndex=True)
        nBase = len(diaSourcesBase)
        nNew = int(nBase/2)

        diaSourcesNew = makeDiaSources(nNew, self.diaObjects["diaObjectId"].to_numpy(), self.exposure,
                                       self.rng)
        diaSourcesNew = convertDataFrameToSdmSchema(task.schema, diaSourcesNew, "DiaSource", skipIndex=True)
        diaSourcesTest = task.mergeCatalogs(diaSourcesBase, diaSourcesNew, tableName="DiaSource")
        self.assertEqual(len(diaSourcesTest), nBase + nNew)
        diaSourcesExtract1 = diaSourcesTest.iloc[:nBase]
        diaSourcesExtract2 = diaSourcesTest.iloc[nBase:]

        pd.testing.assert_frame_equal(diaSourcesBase, diaSourcesExtract1)
        pd.testing.assert_frame_equal(diaSourcesNew, diaSourcesExtract2)

    def test_updateObjectTable(self):
        """Test that the diaObject record is updated with the number of
        diaSources.
        """
        config = self._makeDefaultConfig(config_file=self.config_file.name, doPackageAlerts=False)
        task = DiaPipelineTask(config=config)
        nObjects = 20
        nSrcPerObject = 10
        nExtraSources = 5
        nSources = nSrcPerObject*nObjects + nExtraSources
        expectedSourcesPerObject = nSrcPerObject*np.ones(nObjects)
        expectedSourcesPerObject[:nExtraSources] += 1
        diaObjects = makeDiaObjects(nObjects, self.exposure, self.rng)
        diaSources = makeDiaSources(nSources, diaObjects["diaObjectId"].to_numpy(), self.exposure, self.rng)
        updatedDiaObjects = task.updateObjectTable(diaObjects, diaSources)
        self.assertTrue(np.all(updatedDiaObjects.nDiaSources.values == expectedSourcesPerObject))

    def test_diaCalculationAllBands(self):
        """Test that the full DiaPipelineTask.run computes per-band
        psfFluxMean for all bands with source data and NaN where absent.
        """
        config = self._makeDefaultConfig(
            config_file=self.config_file.name,
            doPackageAlerts=False,
            doSolarSystemAssociation=False,
            doReloadDiaSources=False,
        )
        task = DiaPipelineTask(config=config)
        task.testDataFrameIndex = lambda x: False

        nObjects = 3
        diaObjects = makeDiaObjects(nObjects, self.exposure, self.rng)
        diaObjectIds = diaObjects["diaObjectId"].to_numpy()

        # Synthesize preloadedDiaSources in g, r, and i bands with known
        # psfFlux values.  These represent the historical source catalog.
        bands_with_data = ["g", "r", "i"]
        rows = []
        srcId = 1
        for band in bands_with_data:
            for i, objId in enumerate(diaObjectIds):
                nSrc = 3
                for j in range(nSrc):
                    rows.append({
                        "diaSourceId": srcId,
                        "diaObjectId": objId,
                        "band": band,
                        "ra": diaObjects.iloc[i]["ra"],
                        "dec": diaObjects.iloc[i]["dec"],
                        "midpointMjdTai": 58000.0 + srcId,
                        "psfFlux": 1000.0 + srcId * 10,
                        "psfFluxErr": 10.0,
                    })
                    srcId += 1
        preloadedDiaSources = pd.DataFrame(rows)
        preloadedDiaSources = convertDataFrameToSdmSchema(
            task.schema, preloadedDiaSources, "DiaSource", skipIndex=True
        )
        preloadedDiaSources.set_index(
            ["diaObjectId", "band", "diaSourceId"], inplace=True, drop=False
        )

        # The new diaSourceTable for this visit (band=g) needs to associate
        # with existing objects.  Use the same positions as the diaObjects.
        newSrcRows = []
        for i, objId in enumerate(diaObjectIds):
            newSrcRows.append({
                "diaSourceId": srcId,
                "diaObjectId": 0,
                "ssObjectId": 0,
                "band": "g",
                "ra": diaObjects.iloc[i]["ra"],
                "dec": diaObjects.iloc[i]["dec"],
                "midpointMjdTai": 58100.0,
                "psfFlux": 1500.0,
                "psfFluxErr": 15.0,
            })
            srcId += 1
        diaSourceTable = pd.DataFrame(newSrcRows)

        preloadedDiaForcedSources = pd.DataFrame(
            columns=["diaObjectId", "diaForcedSourceId"]
        ).set_index(["diaObjectId", "diaForcedSourceId"], drop=False)

        with patch.multiple(task, apdb=DEFAULT, diaForcedSource=DEFAULT):
            result = task.run(
                diaSourceTable,
                None,
                self.diffim,
                self.exposure,
                self.template,
                preloadedDiaObjects=diaObjects,
                preloadedDiaSources=preloadedDiaSources,
                preloadedDiaForcedSources=preloadedDiaForcedSources,
                band="g",
                idGenerator=IdGenerator(),
            )

        outputDiaObjects = result.diaObjects

        # Bands with data should have finite psfFluxMean.
        for band in bands_with_data:
            col = f"{band}_psfFluxMean"
            self.assertIn(col, outputDiaObjects.columns)
            vals = outputDiaObjects[col].to_numpy()
            self.assertTrue(
                np.all(np.isfinite(vals)),
                f"{col} should be finite for all objects but got {vals}"
            )

        # Bands without data should have NaN psfFluxMean.
        bands_without_data = [b for b in config.validBands
                              if b not in bands_with_data]
        for band in bands_without_data:
            col = f"{band}_psfFluxMean"
            if col in outputDiaObjects.columns:
                vals = outputDiaObjects[col].to_numpy()
                self.assertTrue(
                    np.all(np.isnan(vals)),
                    f"{col} should be NaN (no data in {band}) but got {vals}"
                )


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
