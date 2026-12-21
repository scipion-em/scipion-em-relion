"""The accumulated-motion plot reads the micrographs Set itself, never its file (asking for a Set's file
makes some storages write a whole copy of it)."""
import os
import shutil
import tempfile
import unittest

import matplotlib
matplotlib.use("Agg")

import pyworkflow.object as pwobj
from pwem.objects import Micrograph, SetOfMicrographs

from relion.viewers.viewer_motioncor import RelionMotioncorrViewer


class TestMotionPlot(unittest.TestCase):

    def setUp(self):
        self.folder = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.folder, ignore_errors=True)

    def test_TheMotionOfEachMicrographIsPlottedInIdOrder(self):
        micSet = SetOfMicrographs(filename=os.path.join(self.folder, "micrographs.sqlite"))
        micSet.setSamplingRate(1.0)
        for total in (3.0, 5.0):
            mic = Micrograph(location=os.path.join(self.folder, "mic%d.mrc" % total))
            mic._rlnAccumMotionTotal = pwobj.Float(total)
            mic._rlnAccumMotionEarly = pwobj.Float(total / 3)
            mic._rlnAccumMotionLate = pwobj.Float(total * 2 / 3)
            micSet.append(mic)
        micSet.write()

        def refuse():
            raise AssertionError("The Set was asked for its file")
        micSet.getFileName = refuse

        plotter = RelionMotioncorrViewer._plotAccumulatedMotion(micSet)

        lines = plotter.getLastSubPlot().get_lines()
        self.assertEqual([line.get_label() for line in lines],
                         ["rlnAccumMotionTotal", "rlnAccumMotionEarly", "rlnAccumMotionLate"])
        self.assertEqual(list(lines[0].get_xdata()), [1, 2])
        self.assertEqual(list(lines[0].get_ydata()), [3.0, 5.0])
        micSet.close()


if __name__ == "__main__":
    unittest.main()
