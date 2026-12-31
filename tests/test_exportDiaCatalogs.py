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

import os
import tempfile
import unittest

import astropy.units as u
import numpy as np

import lsst.utils.tests
from lsst.ap.association.exportDiaCatalogs import (
    ExportDiaCatalogsConfig,
    ExportDiaCatalogsConnections,
    ExportDiaCatalogsTask,
)
from lsst.dax.apdb import Apdb, ApdbSql
from utils_tests import makeDiaForcedSources, makeDiaObjects, makeDiaSources, makeExposure, makeRegionTime


class TestExportDiaCatalogs(lsst.utils.tests.TestCase):
    """Tests for the export of the APDB."""

    def testRun(self):
        """Test that all objects, sources and forced sources are exported."""
        rng = np.random.default_rng(1234)
        exposure = makeExposure(False, False)
        regionTime = makeRegionTime(exposure=exposure)
        objects = makeDiaObjects(20, exposure, rng)
        ids = objects["diaObjectId"].to_numpy()
        with tempfile.TemporaryDirectory() as directory:
            apdbConfig = ApdbSql.init_database(db_url=f"sqlite:///{directory}/apdb.db")
            path = os.path.join(directory, "apdb.yaml")
            apdbConfig.save(path)
            Apdb.from_config(apdbConfig).store(
                regionTime.timespan.begin.tai - 30*u.day,
                objects,
                makeDiaSources(100, ids, exposure, rng),
                makeDiaForcedSources(200, ids, exposure, rng),
            )
            task = ExportDiaCatalogsTask(config=ExportDiaCatalogsConfig(apdb_config_url=path))
            results = task.run(regionTime)
        self.assertEqual(len(results.diaObjects), 20)
        self.assertEqual(len(results.diaSources), 100)
        self.assertEqual(len(results.diaForcedSources), 200)

    def testOutputs(self):
        """Test that catalogs that are not loaded are not outputs."""
        config = ExportDiaCatalogsConfig()
        self.assertEqual(
            ExportDiaCatalogsConnections(config=config).outputs,
            {"diaObjects", "diaSources", "diaForcedSources"},
        )
        config.doLoadDiaSources = False
        self.assertEqual(
            ExportDiaCatalogsConnections(config=config).outputs, {"diaObjects", "diaForcedSources"}
        )


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
