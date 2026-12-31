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

import unittest
import unittest.mock

import numpy as np
import pyarrow as pa

import lsst.geom as geom
import lsst.utils.tests
from lsst.ap.association.mpSkyEphemerisQuery import ELEMENTS_LIST, MPSkyEphemerisQueryTask


class TestMPSkyEphemerisQuery(lsst.utils.tests.TestCase):
    """Tests for reading the replies of the ephemeris service."""

    def query(self, columns):
        """Run a query with a reply that has two objects.

        Parameters
        ----------
        columns : `dict` [`str`, `numpy.ndarray`]
            Columns of the reply in addition to those that it always has.

        Returns
        -------
        objects, elements : `astropy.table.Table`
            The objects, and their orbital elements or `None`.
        """
        n = 2
        columns = {
            "name": ["2020 AB1", "2021 CD2"],
            "ra": np.array([10.0, 10.1]),
            "dec": np.array([-5.0, -5.1]),
            "tmin": np.full(n, 60000.0),
            "tmax": np.full(n, 60001.0),
        } | columns
        stream = pa.BufferOutputStream()
        pa.ipc.write_tensor(pa.Tensor.from_numpy(np.zeros((5, 3, n))), stream)
        pa.ipc.write_tensor(pa.Tensor.from_numpy(np.zeros((5, 3))), stream)
        batch = pa.record_batch(columns)
        with pa.ipc.new_stream(stream, batch.schema) as writer:
            writer.write_batch(batch)

        with unittest.mock.patch("requests.get") as get:
            get.return_value.content = stream.getvalue().to_pybytes()
            return MPSkyEphemerisQueryTask()._mpSkyConeSearch(
                geom.SpherePoint(10, -5, geom.degrees), 60000.5, 1.0, "http://localhost"
            )

    def testMagnitudes(self):
        """Test that the predicted magnitudes of the reply are kept."""
        objects, _ = self.query({"Vmag": np.array([21.5, 23.25])})
        np.testing.assert_array_equal(objects["trailedSourceMagTrue"], [21.5, 23.25])

    def testNoMagnitudes(self):
        """Test that the magnitudes are NaN if the reply has none."""
        objects, _ = self.query({})
        self.assertTrue(np.all(np.isnan(objects["trailedSourceMagTrue"])))

    def testElements(self):
        """Test that the orbital elements of the reply are kept."""
        objects, elements = self.query({name: np.array([1.0, 2.0]) for name in ELEMENTS_LIST})
        self.assertEqual(len(objects), 2)
        self.assertEqual(elements.colnames, ELEMENTS_LIST)
        np.testing.assert_array_equal(elements["q"], [1.0, 2.0])

    def testNoElements(self):
        """Test that a reply without orbital elements gives the objects."""
        objects, elements = self.query({})
        self.assertEqual(list(objects["ObjID"]), ["2020 AB1", "2021 CD2"])
        self.assertEqual(len(set(objects["ssObjectId"])), 2)
        self.assertIsNone(elements)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
