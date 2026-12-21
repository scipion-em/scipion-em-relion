# **************************************************************************
# *
# * Authors:     Mikel Iceta (miceta@cnb.csic.es)                     [1]
# *
# * [1] Unidad de  Biocomputacion, Centro Nacional de Biotecnologia, CSIC (CNB-CSIC)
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
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

""" Extracting again the particles of an existing set.

The micrographs are synthetic, with a Gaussian spot in the true position of
every particle, so it is possible to check where each box has been taken from
in the images themselves. It runs relion_preprocess, but needs no GPU.
"""

import numpy as np
from emtable import Table

from pwem.constants import ALIGN_2D, ALIGN_PROJ, ALIGN_NONE
from pwem.emlib.image import ImageHandler
from pwem.objects import (Acquisition, Coordinate, CTFModel, Particle,
                          Transform)
from pwem.protocols import ProtImportMicrographs
from pyworkflow.object import Float, Integer, Pointer
from pyworkflow.tests import BaseTest, setupTestProject

import relion.convert
from relion.convert.convert31 import OpticsGroups
from ..protocols import ProtRelionExtractParticles


MIC_SIZE = 512
MIC_SAMPLING = 1.5
BIN = 4  # binning of the input particles
BOX = 64
SIGMA = 3.

# Where the spots are, by micrograph. They are not multiples of the binning,
# and the last one of the first micrograph is close to the edge.
SPOTS = {1: [(203, 166), (301, 99), (255, 383), (21, 250)],
         2: [(150, 317), (397, 205)]}
# The boxes were picked this far from the spots, in micrograph pixels
OFFSET = (9, -7)
ANGLES = (40., 70., 25.)

OPTICS = """
data_optics

loop_
_rlnOpticsGroupName #1
_rlnOpticsGroup #2
_rlnVoltage #3
_rlnSphericalAberration #4
_rlnAmplitudeContrast #5
_rlnImagePixelSize #6
_rlnImageSize #7
_rlnImageDimensionality #8
_rlnCtfDataAreCtfPremultiplied #9
partsA  1  300.0  2.7  0.1  6.0  16  2  1
partsB  2  300.0  2.7  0.1  6.0  16  2  1
"""


class TestRelionReextract(BaseTest):
    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls._createMicrographs()
        cls.particles = {alignType: cls._createParticles(name, alignType)
                         for name, alignType in [('particlesNone', ALIGN_NONE),
                                                 ('particles2D', ALIGN_2D),
                                                 ('particlesProj', ALIGN_PROJ)]}

    @classmethod
    def _createMicrographs(cls):
        y, x = np.mgrid[:MIC_SIZE, :MIC_SIZE]
        rng = np.random.RandomState(0)

        for micId, spots in SPOTS.items():
            data = rng.normal(0, 0.1, (MIC_SIZE, MIC_SIZE))
            for xs, ys in spots:
                data += 10 * np.exp(-((x - xs) ** 2 + (y - ys) ** 2)
                                    / (2 * SIGMA ** 2))
            img = ImageHandler().createImage()
            img.setData(data.astype(np.float32))
            img.write(cls.proj.getTmpPath('mic_%02d.mrc' % micId))

        cls.protImport = cls.newProtocol(
            ProtImportMicrographs, filesPath=cls.proj.getTmpPath(),
            filesPattern='mic_*.mrc', samplingRate=MIC_SAMPLING, voltage=300,
            copyFiles=True)
        cls.launchProtocol(cls.protImport)
        cls.mics = cls.protImport.outputMicrographs

    @classmethod
    def _createParticles(cls, name, alignType):
        """ Binned particles, like those in a 2D classification. """
        prot = cls.protImport
        stack = prot._getExtraPath(name + '.mrcs')
        img = ImageHandler().createImage()
        size = BOX // BIN
        coords = prot._createSetOfCoordinates(
            Pointer(prot, extended='outputMicrographs'), suffix=name)
        coords.setBoxSize(BOX)
        particles = prot._createSetOfParticles(suffix=name)
        particles.setSamplingRate(MIC_SAMPLING * BIN)
        particles.setAcquisition(Acquisition(
            magnification=10000, voltage=300, sphericalAberration=2.7,
            amplitudeContrast=0.1))
        OpticsGroups.fromString(OPTICS).toImages(particles)
        particles.setHasCTF(True)
        # corrected, unlike the micrographs
        particles.setIsPhaseFlipped(True)
        particles.setIsAmplitudeCorrected(True)
        particles.setAlignment(alignType)

        reader = relion.convert.createReader(
            alignType=alignType, pixelSize=MIC_SAMPLING * BIN)
        table = Table(columns=['rlnOriginXAngst', 'rlnOriginYAngst',
                               'rlnAngleRot', 'rlnAngleTilt', 'rlnAnglePsi'])
        table.addRow(OFFSET[0] * MIC_SAMPLING, OFFSET[1] * MIC_SAMPLING,
                     *ANGLES)
        alignment = next(iter(table))

        for mic in cls.mics:
            mic = mic.clone()
            for xs, ys in SPOTS[mic.getObjId()]:
                i = particles.getSize() + 1
                coord = Coordinate()
                coord.setObjId(i)
                # relion: position of the particle = coordinate - origin
                coord.setPosition(xs + OFFSET[0], ys + OFFSET[1])
                coord.setMicrograph(mic)
                coords.append(coord)

                img.setData(np.zeros((size, size), dtype=np.float32))
                img.write((i, stack))
                part = Particle()
                part.setObjId(i)
                part.setLocation(i, stack)
                part.setSamplingRate(MIC_SAMPLING * BIN)
                partCoord = coord.clone()
                partCoord.setPosition(coord.getX() // BIN, coord.getY() // BIN)
                part.setCoordinate(partCoord)
                part.setMicId(mic.getObjId())
                ctf = CTFModel()
                ctf.setStandardDefocus(10000 + i, 9000 + i, 30)
                part.setCTF(ctf)
                part._rlnOpticsGroup = Integer(1 + i % 2)
                part._rlnRandomSubset = Integer(1 + i // 4)
                if alignType != ALIGN_NONE:
                    part.setTransform(Transform())
                    reader.setParticleTransform(part, alignment)
                particles.append(part)

        prot._defineOutputs(**{'coords' + name: coords})
        particles.setCoordinates(Pointer(prot, extended='coords' + name))
        prot._defineOutputs(**{name: particles})

        return Pointer(prot, extended=name)

    # ------------------------------------------------------------------------
    def _newReextract(self, alignType, **kwargs):
        args = dict(boxSize=BOX, doInvert=False, doNormalize=False,
                    saveFloat16=False, numberOfMpi=1)
        args.update(kwargs)
        prot = self.newProtocol(ProtRelionExtractParticles, **args)
        prot.inputCoordinates.copy(self.particles[alignType])
        prot.inputMicrographs.set(self.protImport)
        prot.inputMicrographs.setExtended('outputMicrographs')

        return prot

    def _reextract(self, alignType, **kwargs):
        prot = self._newReextract(alignType, **kwargs)
        self.launchProtocol(prot)

        return prot

    def _origins(self, particles):
        """ The shifts and angles by particle id, as relion reads them. """
        starFn = self.proj.getTmpPath('particles.star')
        relion.convert.writeSetOfParticles(particles, starFn)

        return {int(row.rlnImageId): row for row in
                Table.iterRows('particles@' + starFn)}

    def _peaks(self, particles):
        """ Position of the spot in each image, from the center of the box
        and in pixels of the images. """
        peaks = {}
        for part in particles:
            img = ImageHandler().read(part)
            data = img.getData()
            self.assertEqual(particles.getXDim(), data.shape[-1])
            data = np.where(data > data.max() / 2, data, 0)
            y, x = np.mgrid[:data.shape[0], :data.shape[1]]
            center = data.shape[0] // 2
            peaks[part.getObjId()] = ((x * data).sum() / data.sum() - center,
                                      (y * data).sum() / data.sum() - center)
        return peaks

    def _check(self, prot, expected, origin=None, binning=1, delta=0.2):
        """ Check that the spots are at the expected position (micrograph
        pixels from the center of the box), and that the alignment has this
        origin (same units) and the same angles. """
        inputParts = prot.inputCoordinates.get()
        output = prot.outputParticles
        spots = [(micId, x, y) for micId in SPOTS for x, y in SPOTS[micId]]

        self.assertEqual(inputParts.getSize(), output.getSize())
        self.assertAlmostEqual(MIC_SAMPLING * binning, output.getSamplingRate())
        self.assertEqual(BOX // binning, output.getXDim())
        self.assertEqual(inputParts.getAlignment(), output.getAlignment())

        # What comes from the input particles
        self.assertTrue(output.hasCTF())
        self.assertFalse(output.isPhaseFlipped())
        self.assertFalse(output.isAmplitudeCorrected())
        og = OpticsGroups.fromImages(output)
        self.assertEqual(['partsA', 'partsB'],
                         [g.rlnOpticsGroupName for g in og])
        for g in og:
            self.assertEqual(0, int(g.rlnCtfDataAreCtfPremultiplied))
            self.assertAlmostEqual(MIC_SAMPLING * binning,
                                   g.rlnImagePixelSize)
            self.assertEqual(BOX // binning, g.rlnImageSize)

        origins = self._origins(output) if origin is not None else None
        peaks = self._peaks(output)

        for part in output:
            i = part.getObjId()
            micId, xs, ys = spots[i - 1]
            self.assertAlmostEqual(MIC_SAMPLING * binning,
                                   part.getSamplingRate())
            self.assertAlmostEqual(10000 + i, part.getCTF().getDefocusU(), 2)
            self.assertEqual(1 + i % 2, part._rlnOpticsGroup.get())
            self.assertEqual(1 + i // 4, part._rlnRandomSubset.get())
            self.assertEqual(micId, part.getMicId())

            # the image
            for k in range(2):
                self.assertAlmostEqual(expected[k], peaks[i][k] * binning,
                                       delta=delta * binning)
            # the coordinate
            x, y = part.getCoordinate().getPosition()
            self.assertAlmostEqual(xs - expected[0], x * binning,
                                   delta=0.51 * binning)
            self.assertAlmostEqual(ys - expected[1], y * binning,
                                   delta=0.51 * binning)
            # the alignment
            if origin is None:
                self.assertIsNone(part.getTransform())
                continue
            row = origins[i]
            self.assertAlmostEqual(origin[0] * MIC_SAMPLING,
                                   row.rlnOriginXAngst, 3)
            self.assertAlmostEqual(origin[1] * MIC_SAMPLING,
                                   row.rlnOriginYAngst, 3)
            self.assertAlmostEqual(ANGLES[2], row.rlnAnglePsi, 3)
            if output.hasAlignmentProj():
                self.assertAlmostEqual(ANGLES[0], row.rlnAngleRot, 3)
                self.assertAlmostEqual(ANGLES[1], row.rlnAngleTilt, 3)

    # The box is at spot + OFFSET, so the spot is at -OFFSET
    NOT_CENTERED = (-OFFSET[0], -OFFSET[1])

    def test_withoutAlignment(self):
        self._check(self._reextract(ALIGN_NONE), self.NOT_CENTERED)

    def test_keep(self):
        for alignType in [ALIGN_2D, ALIGN_PROJ]:
            self._check(self._reextract(alignType),
                        self.NOT_CENTERED, origin=OFFSET)

    def test_apply(self):
        for alignType in [ALIGN_2D, ALIGN_PROJ]:
            prot = self._reextract(
                alignType, applyShifts=True)
            self._check(prot, (0, 0), origin=(0, 0))
            # it would give the positions before applying the shifts
            self.assertFalse(prot.outputParticles.hasCoordinates())

    def test_rescaleAndMpi(self):
        self._check(self._reextract(
            ALIGN_PROJ, applyShifts=True,
            doRescale=True, rescaledSize=BOX // 2, numberOfMpi=2),
            (0, 0), origin=(0, 0), binning=2)
        self._check(self._reextract(
            ALIGN_PROJ, doRescale=True, rescaledSize=BOX // 2),
            self.NOT_CENTERED, origin=OFFSET, binning=2)

    def test_reextractTwice(self):
        """ Applying the shifts and then extracting again has to find the
        particles in their new position. """
        first = self._reextract(
            ALIGN_PROJ, applyShifts=True)
        second = self._newReextract(ALIGN_PROJ)
        second.inputCoordinates.set(first)
        second.inputCoordinates.setExtended('outputParticles')
        self.launchProtocol(second)
        self._check(second, (0, 0), origin=(0, 0))

    def test_discardEdge(self):
        prot = self._reextract(
            ALIGN_2D, doDiscardEdge=True,
            applyShifts=True)
        self.assertEqual([1, 2, 3, 5, 6],
                         [p.getObjId() for p in prot.outputParticles])
        self.assertTrue(any('discarded: *1*' in s for s in prot._summary()))

    def test_validate(self):
        prot = self._newReextract(
            ALIGN_NONE, applyShifts=True)
        # the param is hidden, so whatever it says has no effect
        self.assertEqual([], prot.validate())

        prot = self._newReextract(ALIGN_PROJ)
        prot.inputMicrographs.set(None)
        self.assertIn("Input micrographs", ' '.join(prot.validate()))

        prot = self._newReextract(ALIGN_PROJ)
        prot.inputCoordinates.set(None)
        self.assertIn("cannot be EMPTY", ' '.join(prot.validate()))

    def test_visibleParams(self):
        """ The form depends on the type of the input. """
        prot = self._newReextract(ALIGN_PROJ)

        def _check(**expected):
            for name, visible in expected.items():
                self.assertEqual(visible, prot.evalParamCondition(name), name)

        _check(inputMicrographs=True, applyShifts=True,
               downsampleType=False, ctfRelations=False)

        prot.inputCoordinates.copy(self.particles[ALIGN_NONE])
        _check(inputMicrographs=True, applyShifts=False,
               downsampleType=False, ctfRelations=False)

        prot.inputCoordinates.setExtended('coordsparticlesProj')
        _check(inputMicrographs=False, applyShifts=False,
               downsampleType=True, ctfRelations=True)

        prot.inputCoordinates.copy(self._createFractions())
        _check(inputMicrographs=False, applyShifts=True,
               downsampleType=True, ctfRelations=True)

        prot.inputCoordinates.set(None)
        _check(inputMicrographs=False, applyShifts=False,
               downsampleType=True, ctfRelations=False)

    @classmethod
    def _createFractions(cls):
        """ Coordinates as 'extract coordinates' leaves them after applying
        shifts, in micrographs binned by BIN. """
        prot = cls.protImport
        if not hasattr(prot, 'coordsFrac'):
            mics = prot._createSetOfMicrographs(suffix='binned')
            mics.copyInfo(cls.mics)
            mics.setSamplingRate(MIC_SAMPLING * BIN)
            coords = prot._createSetOfCoordinates(
                Pointer(prot, extended='micsBinned'), suffix='frac')
            coords.setBoxSize(BOX // BIN)
            for mic in cls.mics:
                mic = mic.clone()
                mic.setSamplingRate(MIC_SAMPLING * BIN)
                mics.append(mic)
                for spot in SPOTS[mic.getObjId()]:
                    coord = Coordinate()
                    coord.setObjId(coords.getSize() + 1)
                    coord.setPosition(*(round(c / BIN) for c in spot))
                    coord.setMicrograph(mic)
                    coord.xFrac = Float(coord.getX() - spot[0] / BIN)
                    coord.yFrac = Float(coord.getY() - spot[1] / BIN)
                    coords.append(coord)
            prot._defineOutputs(micsBinned=mics)
            prot._defineOutputs(coordsFrac=coords)

        return Pointer(prot, extended='coordsFrac')

    def _extractFractions(self, **kwargs):
        prot = self._newReextract(ALIGN_NONE, downsampleType=1, **kwargs)
        prot.inputCoordinates.copy(self._createFractions())
        self.launchProtocol(prot)

        return prot.outputParticles

    def test_coordinatesWithShifts(self):
        spots = [spot for micId in SPOTS for spot in SPOTS[micId]]

        # Without applying them, the boxes are up to half a binned pixel off
        output = self._extractFractions()
        peaks = self._peaks(output)
        for part in output:
            i = part.getObjId()
            for k in range(2):
                off = spots[i - 1][k] - round(spots[i - 1][k] / BIN) * BIN
                self.assertAlmostEqual(off, peaks[i][k], delta=0.2)
        self.assertTrue(any(abs(p) > 1 for peak in peaks.values()
                            for p in peak))

        for binning in [1, 2]:
            output = self._extractFractions(
                applyShifts=True, doRescale=binning > 1,
                rescaledSize=BOX // binning)
            self.assertEqual(len(spots), output.getSize())
            peaks = self._peaks(output)
            for part in output:
                i = part.getObjId()
                coord = part.getCoordinate()
                for k in range(2):
                    self.assertAlmostEqual(0, peaks[i][k], delta=0.2)
                    self.assertAlmostEqual(spots[i - 1][k] / binning,
                                           coord.getPosition()[k], delta=0.51)
                # everything could be applied
                self.assertAlmostEqual(0, coord.xFrac.get(), 4)
                self.assertAlmostEqual(0, coord.yFrac.get(), 4)

    def test_micrographWithoutCoordinates(self):
        """ All the coordinates of a micrograph may be at the edge. """
        prot = self.protImport
        coords = prot._createSetOfCoordinates(
            Pointer(prot, extended='outputMicrographs'), suffix='edge')
        coords.setBoxSize(BOX)
        for micId, x in [(1, 5), (1, 8), (2, 5), (2, 200)]:
            coord = Coordinate()
            coord.setObjId(coords.getSize() + 1)
            coord.setPosition(x, 200)
            coord.setMicrograph(self.mics[micId])
            coords.append(coord)
        prot._defineOutputs(coordsEdge=coords)

        for batchSize in [0, 2]:
            extract = self._newReextract(ALIGN_NONE, downsampleType=0,
                                         doDiscardEdge=True,
                                         streamingBatchSize=batchSize)
            extract.inputCoordinates.copy(Pointer(prot, extended='coordsEdge'))
            self.launchProtocol(extract)
            self.assertEqual([4], [p.getObjId()
                                   for p in extract.outputParticles])

    def test_coordinatesAreWrittenOnce(self):
        """ In streaming, the same file may be written twice. """
        fn = self.proj.getTmpPath('twice.coords.star')
        coord = Coordinate(x=10, y=20)
        for i in range(2):
            relion.convert.writeMicCoordinates(None, [coord], fn)
        self.assertEqual(1, len(list(Table(fileName=fn))))

    def test_applyKeepsTheFraction(self):
        """ The part of the shifts smaller than a pixel is not lost. """
        prot = self.protImport
        if not hasattr(prot, 'particlesFrac'):
            particles = prot._createSetOfParticles(suffix='frac')
            source = self.particles[ALIGN_PROJ].get()
            particles.copyInfo(source)
            row = Table(columns=['rlnOriginXAngst', 'rlnOriginYAngst',
                                 'rlnAngleRot', 'rlnAngleTilt', 'rlnAnglePsi'])
            row.addRow((OFFSET[0] + 0.3) * MIC_SAMPLING,
                       (OFFSET[1] - 0.2) * MIC_SAMPLING, *ANGLES)
            reader = relion.convert.createReader(
                alignType=ALIGN_PROJ, pixelSize=MIC_SAMPLING * BIN)
            alignment = next(iter(row))
            particles.copyItems(
                source, updateItemCallback=lambda part, _:
                reader.setParticleTransform(part, alignment))
            prot._defineOutputs(particlesFrac=particles)

        reextract = self._newReextract(ALIGN_PROJ, applyShifts=True)
        reextract.inputCoordinates.copy(
            Pointer(prot, extended='particlesFrac'))
        self.launchProtocol(reextract)
        self._check(reextract, (0, 0), origin=(0, 0))
        for part in reextract.outputParticles:
            coord = part.getCoordinate()
            self.assertAlmostEqual(0.3, coord.xFrac.get(), 3)
            self.assertAlmostEqual(-0.2, coord.yFrac.get(), 3)
