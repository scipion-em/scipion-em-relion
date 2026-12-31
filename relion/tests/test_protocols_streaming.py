# **************************************************************************
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
""" Protocols working at the same time while the movies are arriving. """

import os
import threading
import time

from pwem.emlib.image import ImageHandler
from pwem.protocols import ProtImportMovies
from pyworkflow.protocol.constants import MODE_RESUME
from pyworkflow.tests import setupTestProject, DataSet
from pyworkflow.utils import magentaStr

from ..protocols import (ProtRelionAutopickLoG, ProtRelionExtractParticles,
                         ProtRelionMotioncor)
from .test_protocols_base import TestRelionBase

MOVIES = 5
SECONDS_BETWEEN_MOVIES = 12
TIMEOUT = 480


class TestRelionStreaming(TestRelionBase):
    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.ds = DataSet.getDataSet('relion30_tutorial')
        cls.moviesDir = os.path.abspath(cls.proj.getTmpPath('movies'))
        os.makedirs(cls.moviesDir)

    def _addMovies(self):
        source = self.ds.getFile('Movies/')
        names = sorted(n for n in os.listdir(source) if n.endswith('.tiff'))

        for name in names[:MOVIES]:
            os.symlink(os.path.join(source, name),
                       os.path.join(self.moviesDir, name))
            time.sleep(SECONDS_BETWEEN_MOVIES)

    def _start(self, prot, output):
        """ Launch it and go on as soon as it has some output. """
        self.proj.launchProtocol(prot, wait=False)
        self._waitOutput(prot, output, sleepTime=2, timeOut=TIMEOUT)
        self.assertTrue(prot.hasAttribute(output),
                        "%s has no output" % prot.getClassName())

    def _isActive(self, prot):
        self.proj._updateProtocol(prot)
        return prot.isActive()

    def _waitUntilFinished(self, prot):
        start = time.time()
        while self._isActive(prot) and time.time() - start < TIMEOUT:
            time.sleep(3)
        self.assertTrue(prot.isFinished(), "%s: %s" % (
            prot.getClassName(), prot.getStatus()))

    def test_moviesToParticles(self):
        print(magentaStr("\n==> Testing relion - movies arriving one by one:"))
        microscope = threading.Thread(target=self._addMovies, daemon=True)
        microscope.start()

        protImport = self.newProtocol(
            ProtImportMovies, filesPath=self.moviesDir, filesPattern='*.tiff',
            samplingRate=0.885, voltage=200, sphericalAberration=1.4,
            dosePerFrame=1.277, gainFile=self.ds.getFile("Movies/gain.mrc"),
            dataStreaming=True, timeout=str(4 * SECONDS_BETWEEN_MOVIES),
            fileTimeout='2')
        self._start(protImport, 'outputMovies')

        protMc = self.newProtocol(ProtRelionMotioncor, patchX=1, patchY=1,
                                  doDW=True, numberOfThreads=3)
        protMc.inputMovies.set(protImport.outputMovies)
        self._start(protMc, 'outputMicrographsDoseWeighted')

        # The movies are not a multiple of the batch
        protPick = self.newProtocol(
            ProtRelionAutopickLoG, boxSize=200, minDiameter=150,
            maxDiameter=180, streamingBatchSize=2)
        protPick.inputMicrographs.set(protMc.outputMicrographsDoseWeighted)
        self._start(protPick, 'outputCoordinates')

        protExtract = self.newProtocol(
            ProtRelionExtractParticles, boxSize=256, doRescale=True,
            rescaledSize=64, doInvert=True, streamingBatchSize=1)
        protExtract.inputCoordinates.set(protPick.outputCoordinates)
        self._start(protExtract, 'outputParticles')

        print(magentaStr("\n==> Stop the extraction and continue it:"))
        self.proj.stopProtocol(protExtract)
        protExtract.runMode.set(MODE_RESUME)
        self.proj.launchProtocol(protExtract, wait=False)
        self.assertTrue(microscope.is_alive() or
                        self._isActive(protImport),
                        "It has to continue while there are movies to come")

        for prot in (protImport, protMc, protPick, protExtract):
            self._waitUntilFinished(prot)

        mics = protMc.outputMicrographsDoseWeighted
        coords = protPick.outputCoordinates
        particles = protExtract.outputParticles
        self.assertEqual(MOVIES, mics.getSize())
        self.assertEqual(MOVIES, protMc.outputMovies.getSize())

        # Nothing lost and nothing repeated
        self.assertEqual(MOVIES, len(coords.getUniqueValues('_micId')))
        self.assertGreater(coords.getSize(), 0)
        self.assertEqual(coords.getSize(), particles.getSize())
        self.assertEqual({c.getObjId() for c in coords},
                         {p.getObjId() for p in particles})
        self.assertEqual({(c.getObjId(), c.getMicId()) for c in coords},
                         {(p.getObjId(), p.getMicId()) for p in particles})

        # nor extracted twice
        for fileName in particles.getUniqueValues('_filename'):
            stackSize = ImageHandler().getDimensions(fileName)[-1]
            self.assertEqual(stackSize, sum(
                1 for p in particles if p.getFileName() == fileName))

        for output in (mics, protMc.outputMovies, coords, particles):
            self.assertTrue(output.isStreamClosed())
