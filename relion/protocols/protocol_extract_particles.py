# **************************************************************************
# *
# * Authors:     J.M. De la Rosa Trevin (delarosatrevin@scilifelab.se) [1]
# *
# * [1] SciLifeLab, Stockholm University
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

import os
from collections import defaultdict

from pyworkflow.object import Set, Integer, Float, Pointer
import pyworkflow.utils as pwutils
from pyworkflow.protocol.constants import STATUS_FINISHED
import pyworkflow.protocol.params as params
from pyworkflow.constants import PROD

from pwem.protocols import ProtExtractParticles
from pwem.constants import (ALIGN_NONE, ALIGN_2D, ALIGN_PROJ, RELATION_CTF)
from pwem.emlib.image import ImageHandler
from pwem.objects import Particle, Acquisition, SetOfParticles

import relion.convert
from relion import Plugin
from relion.convert.convert31 import OpticsGroups
from relion.constants import OTHER, SAME_AS_PICKING
from .protocol_base import ProtRelionBase


class ProtRelionExtractParticles(ProtExtractParticles, ProtRelionBase):
    """ Protocol to extract particles using a set of coordinates.

    It can also re-extract an existing set of particles, for instance with
    a different box size or binning, keeping their CTF and alignment.
    """

    _label = 'particles extraction'
    _devStatus = PROD

    def __init__(self, **kwargs):
        ProtExtractParticles.__init__(self, **kwargs)

    # -------------------------- DEFINE param functions -----------------------
    def _defineParams(self, form):
        """ The same params as the base class, but the input can also be a set
        of particles. """
        fromParts = 'isinstance(inputCoordinates, SetOfParticles)'

        form.addSection(label='Input')

        # It keeps the name from when it was only for coordinates, since the
        # base class and the existing projects use it
        form.addParam('inputCoordinates', params.PointerParam,
                      # without spaces, or the form does not suggest particles
                      pointerClass='SetOfCoordinates,SetOfParticles',
                      important=True,
                      label="Input coordinates or particles",
                      help='Select _coordinates_ to extract particles from '
                           'the output of a picking.\n'
                           'Select _particles_ to extract again the ones of '
                           'an existing set, for instance with another box '
                           'size or binning after discarding the bad ones. '
                           'They need to have coordinates. '
                           'The output particles keep the ids, CTF, optics '
                           'groups and alignment of the input.')

        form.addParam('downsampleType', params.EnumParam,
                      choices=['same as picking', 'other'],
                      default=SAME_AS_PICKING, important=True,
                      condition='not %s' % fromParts,
                      display=params.EnumParam.DISPLAY_HLIST,
                      label='Micrographs source',
                      help='By default the particles will be extracted '
                           'from the micrographs used in the picking '
                           'step ( _same as picking_ option ). \n'
                           'If you select _other_ option, you must provide '
                           'a different set of micrographs to extract from. \n'
                           '*Note*: In the _other_ case, ensure that provided '
                           'micrographs and coordinates are related '
                           'by micName or by micId. Difference in pixel size '
                           'will be handled automatically.')

        form.addParam('inputMicrographs', params.PointerParam, allowsNull=True,
                      pointerClass='SetOfMicrographs',
                      condition='%s or downsampleType != %d'
                                % (fromParts, SAME_AS_PICKING),
                      important=True, label='Input micrographs',
                      help='Select the SetOfMicrographs from which to '
                           'extract. Input particles are matched with the '
                           'micrographs by micName, and any difference in '
                           'pixel size is handled automatically.')

        form.addParam('applyShifts', params.BooleanParam, default=False,
                      # _hasShifts is a method of this protocol
                      condition='inputCoordinates is not None and _hasShifts',
                      label='Apply shifts?',
                      help='The input has shifts that have not been applied: '
                           'those of the alignment of the particles, or the '
                           'fraction left in the coordinates by the protocol '
                           '_extract coordinates_.\n'
                           'If set to Yes, the boxes are moved to center the '
                           'particles, and the shifts of the output are zero. '
                           'Only whole micrograph pixels can be applied, the '
                           'rest is stored as xFrac and yFrac in the '
                           'coordinates.\n'
                           'If set to No, the particles are extracted from '
                           'their current position and keep their shifts.\n'
                           'The angles are kept in both cases.')

        form.addParam('ctfRelations', params.RelationParam, allowsNull=True,
                      condition='inputCoordinates is not None and not %s'
                                % fromParts,
                      relationName=RELATION_CTF,
                      attributeName='getInputMicrographs',
                      label='CTF estimation',
                      help='Choose some CTF estimation related to input '
                           'micrographs. \n CTF estimation is needed if you '
                           'want to do phase flipping or you want to '
                           'associate CTF information to the particles.')

        self._definePreprocessParams(form)

    def _definePreprocessParams(self, form):
        form.addParam('boxSize', params.IntParam,
                      label='Particle box size (px)',
                      allowsPointers=True,
                      help='This is size of the boxed particles (in pixels).')

        form.addParam('doDiscardEdge', params.BooleanParam, default=False,
                      label='Discard particles at the edge?',
                      help='If set to Yes, the coordinates whose box does '
                           'not fit entirely inside the micrograph are left '
                           'out, and the output has fewer particles than '
                           'there were coordinates.\n'
                           'RELION has no option for this: it extracts them '
                           'anyway and fills the part of the box that sticks '
                           'out with the nearest pixels inside the '
                           'micrograph, which smears lines along that edge '
                           'of the particle. This is done on the Scipion '
                           'side, before the coordinates are handed over.')

        form.addParam('doRescale', params.BooleanParam, default=False,
                      label='Rescale particles?',
                      help='If set to Yes, particles will be re-scaled. '
                           'Note that the re-scaled size below will be in '
                           'the down-scaled images.')

        form.addParam('rescaledSize', params.IntParam, default=128,
                      validators=[params.Positive],
                      condition='doRescale',
                      label='Re-scaled size (px)',
                      help='Final size in pixels of the extracted particles. '
                           'The provided value should be an even number. ')

        form.addParam('saveFloat16', params.BooleanParam, default=True,
                      label="Write output in float16?",
                      help="Relion can write output images in float16 "
                           "MRC (mode 12) format to save disk space. "
                           "By default, float32 format is used.")

        form.addSection(label='Preprocess')

        form.addParam('doInvert', params.BooleanParam, default=None,
                      label='Invert contrast?',
                      help='Invert the contrast if your particles are black '
                           'over a white background.  Xmipp, Spider, Relion '
                           'and Eman require white particles over a black '
                           'background. Frealign (up to v9.07) requires black '
                           'particles over a white background')

        form.addParam('doNormalize', params.BooleanParam, default=True,
                      label='Normalize particles?',
                      help='If set to Yes, particles will be normalized in '
                           'the way RELION prefers it.')

        form.addParam('backDiameter', params.IntParam, default=-1,
                      condition='doNormalize',
                      label='Diameter background circle before scaling (px)',
                      help='Particles will be normalized to a mean value of '
                           'zero and a standard-deviation of one for all '
                           'pixels in the background area. The background area '
                           'is defined as all pixels outside a circle with '
                           'this given diameter in pixels (before rescaling). '
                           'When specifying a negative value, a default value '
                           'of 75% of the Particle box size will be used.')

        form.addParam('stddevWhiteDust', params.FloatParam, default=-1,
                      condition='doNormalize',
                      label='Stddev for white dust removal: ',
                      help='Remove very white pixels from the extracted '
                           'particles. Pixels values higher than this many '
                           'times the image stddev will be replaced with '
                           'values from a Gaussian distribution. \n'
                           'Use negative value to switch off dust removal.')

        form.addParam('stddevBlackDust', params.FloatParam, default=-1,
                      condition='doNormalize',
                      label='Stddev for black dust removal: ',
                      help='Remove very black pixels from the extracted '
                           'particles. Pixels values higher than this many '
                           'times the image stddev will be replaced with '
                           'values from a Gaussian distribution. \n'
                           'Use negative value to switch off dust removal.')

        self._defineStreamingParams(form)

        form.addParallelSection(threads=0, mpi=4)

    # -------------------------- INSERT steps functions -----------------------
    def _insertAllSteps(self):
        if not self._fromParticles():
            ProtExtractParticles._insertAllSteps(self)
            return

        # The particles are extracted all at once, without streaming
        self._insertFunctionStep(self.convertInputStep,
                                 self.getInputMicrographs().getObjId(),
                                 needsGPU=False)
        self._insertFunctionStep(self.reextractStep, needsGPU=False)
        self._insertFunctionStep(self.createReextractOutputStep,
                                 needsGPU=False)

    def _stepsCheck(self):
        if not self._fromParticles():
            ProtExtractParticles._stepsCheck(self)

    def _insertInitialSteps(self):
        self._setupBasicProperties()

        # used to convert micrographs if not in .mrc format
        self._ih = ImageHandler()

        # dict to map between micrographs and its coordinates file
        self._micCoordStarDict = {}

        # When no streaming, it doesn't make sense the default value of
        # batch size = 1, so let's use 0 to extract all micrographs at once
        if not self._isStreamOpen() and self._getStreamingBatchSize() == 1:
            self.info("WARNING: The batch size of 1 does not make sense when "
                      "not in streaming...changed value to 0 (extract all).")
            self.streamingBatchSize.set(0)

        return [self._insertFunctionStep(self.convertInputStep,
                                         self.getInputMicrographs().getObjId(),
                                         needsGPU=False)]

    def _doNothing(self, *args):
        pass  # used to avoid some streaming functions

    # -------------------------- STEPS functions ------------------------------
    def convertInputStep(self, micsId):
        self.info("Relion version:")
        self.runJob("relion_refine --version", "", numberOfMpi=1)
        self.info("Detected version from config: %s"
                  % Plugin.getActiveVersion())

    def _convertCoordinates(self, mic, coordList):
        relion.convert.writeMicCoordinates(
            mic, coordList, self._getMicPos(mic), getPosFunc=self._getPos)

    def _extractMicrograph(self, mic, params):
        """ Extract particles from one micrograph, ignore if the .star
        with the coordinates is not present. """
        self._extractMicrographList([mic], params)

    def _extractMicrographList(self, micList, params):
        if len(micList) <= 0:  # do not process when empty list, need to check this properly
            return

        if self.doDiscardEdge:
            # Replace the list, not just what is written: the output is
            # matched back against it later on
            for mic in micList:
                self.coordDict[mic.getObjId()] = self._discardEdgeCoords(
                    mic, self.coordDict[mic.getObjId()])

            micList = [mic for mic in micList
                       if self.coordDict[mic.getObjId()]]
            if not micList:
                return

        workingDir = self.getWorkingDir()
        micsStar = self._getMicsStar(micList)
        og = OpticsGroups.fromImages(self.getInputMicrographs())
        starWriter = relion.convert.createWriter(rootDir=workingDir,
                                                 outputDir=self._getTmpPath(),
                                                 optics=og)
        starWriter.writeSetOfMicrographs(micList, self._getPath(micsStar))

        # convert.writeSetOfMicrographs(micList, self._getPath(micsStar),
        #                               alignType=emcts.ALIGN_NONE,
        #                               preprocessImageRow=self._preprocessMicrographRow)

        partsStar = self._getMicParticlesStar(micList)

        for mic in micList:
            micId = mic.getObjId()
            self._convertCoordinates(mic, self.coordDict[micId])
            self._micCoordStarDict[micId] = partsStar

        args = ' --i %s --part_star %s %s' % (micsStar, partsStar, params)

        self.runJob(self._getProgram('relion_preprocess'), args, cwd=workingDir)

    def createOutputStep(self):
        pass

    def reextractStep(self):
        """ Extract the input particles again. """
        particles = self.inputCoordinates.get()
        workingDir = self.getWorkingDir()
        micsStar = 'micrographs_reextract.star'
        partsStar = 'micrographs_reextract_particles.star'

        # A leftover of a previous try would be taken as output of this one
        pwutils.cleanPattern(self._getTmpPath('mic_*_extract.star'))

        positions, mics = self._findPositions()

        micNames = {}  # names in the STAR file, by micrograph id

        def _storeMicName(mic, row):
            micNames[mic.getObjId()] = row['rlnMicrographName']

        micWriter = relion.convert.createWriter(
            rootDir=workingDir, outputDir=self._getTmpPath(),
            optics=OpticsGroups.fromImages(self.getInputMicrographs()))
        micWriter.writeSetOfMicrographs(list(mics.values()),
                                        self._getPath(micsStar),
                                        postprocessImageRow=_storeMicName)

        def _setPosition(part, row):
            if part.getObjId() in positions:
                micId, x, y = positions[part.getObjId()]
                micName = micNames[micId]
            else:
                micName, x, y = 'not_found', 0, 0

            row['rlnMicrographName'] = micName
            row['rlnCoordinateX'], row['rlnCoordinateY'] = x, y
            # relion would also shift the Z of the (2D) coordinate
            row.pop('rlnOriginZAngst', None)

        # Nothing but the shifts is needed, and only to apply them. The
        # output is made from the input set.
        applyShifts = self._mustApplyShifts()
        relion.convert.createWriter().writeSetOfParticles(
            particles, self._getPath(partsStar), writeCtf=False,
            alignType=particles.getAlignment() if applyShifts else ALIGN_NONE,
            postprocessImageRow=_setPosition)

        # There is no --part_star, since relion refuses to write it if the
        # particles and the micrographs do not have the same optics groups
        args = ' --i %s --reextract_data_star %s' % (micsStar, partsStar)
        if applyShifts:
            args += ' --recenter'
        args += self._getCommonArgs()

        self.runJob(self._getProgram('relion_preprocess'), args, cwd=workingDir)

    def createReextractOutputStep(self):
        particles = self.inputCoordinates.get()
        mics = self.getInputMicrographs()
        newSampling = self._getNewSampling()
        applyShifts = self._mustApplyShifts()

        rows = self._readReextracted()
        og = OpticsGroups.fromImages(particles)
        og.updateAll(rlnImagePixelSize=newSampling,
                     rlnImageSize=self.getNewImgSize())
        # the new images come straight from the micrographs
        for label in ['rlnCtfDataAreCtfPremultiplied',
                      'rlnCtfDataArePhaseFlipped']:
            if og.hasColumn(label):
                og.updateAll(**{label: 0})

        outputParts = self._createSetOfParticles()
        outputParts.copyInfo(particles)
        outputParts.setSamplingRate(newSampling)
        outputParts.setIsPhaseFlipped(mics.isPhaseFlipped())
        outputParts.setIsAmplitudeCorrected(mics.isAmplitudeCorrected())
        og.toImages(outputParts)
        if applyShifts:
            # They do not have the positions of the picking any more
            outputParts._coordsPointer = Pointer()

        scaleToMic = mics.getSamplingRate() / newSampling
        scaleShifts = particles.getSamplingRate() / newSampling

        def _updateParticle(part, _):
            row = rows.get(part.getObjId(), None)
            if row is None:
                part._appendItem = False
                return

            location, (x, y), (xOff, yOff) = row
            part.setLocation(*location)
            part.setSamplingRate(newSampling)
            coord = part.getCoordinate()
            coord.setPosition(int(round(x * scaleToMic)),
                              int(round(y * scaleToMic)))
            if applyShifts:
                part.getTransform().setShifts(0, 0, 0)
                self._setFractions(coord, xOff / newSampling,
                                   yOff / newSampling)
            elif part.hasTransform():
                part.getTransform().scaleShifts(scaleShifts)

        outputParts.copyItems(particles, updateItemCallback=_updateParticle)

        if outputParts.isEmpty():
            raise ValueError("There are no output particles, all of them "
                             "have been discarded.")

        missing = particles.getSize() - outputParts.getSize()
        if missing:
            self.info("%d of %d input particles are not in the output."
                      % (missing, particles.getSize()))

        self._defineOutputs(outputParticles=outputParts)
        self._defineTransformRelation(self.inputCoordinates, outputParts)
        self._defineSourceRelation(self.inputMicrographs, outputParts)

    # -------------------------- INFO functions -------------------------------
    def _validate(self):
        errors = []

        if self.doNormalize and self.backDiameter > self.boxSize:
            errors.append("Background diameter for normalization should "
                          "be equal or less than the box size.")

        if self._fromParticles():
            errors += self._validateParticles()
            if errors:
                return errors

        if self.doDiscardEdge:
            micDim = self.getInputMicrographs().getDim()
            if micDim is not None and int(self.boxSize) > min(micDim[:2]):
                errors.append("The box (%d px) is larger than the "
                              "micrographs (%d x %d px), so discarding the "
                              "particles at the edge would discard every "
                              "single one." % (int(self.boxSize),
                                               micDim[0], micDim[1]))

        if self.doRescale and self.rescaledSize.get() % 2 == 1:
            errors.append("Only re-scaling to even-sized images is allowed "
                          "in RELION.")

        return errors

    def _validateParticles(self):
        errors = []
        particles = self.inputCoordinates.get()
        mics = self.inputMicrographs.get()

        if mics is None:
            errors.append("Input micrographs are needed to extract the "
                          "particles from.")
        elif mics.isStreamOpen() or particles.isStreamOpen():
            errors.append("Extracting from particles does not work in "
                          "streaming: wait until the input particles and "
                          "micrographs are complete.")

        first = particles.getFirstItem()

        if first is None or not first.hasCoordinate():
            errors.append("The input particles do not have coordinates.")

        if (self._mustApplyShifts() and
                particles.getAlignment() not in [ALIGN_2D, ALIGN_PROJ]):
            errors.append("The shifts of the input particles cannot be "
                          "applied, since their alignment is neither 2D nor "
                          "projection.")

        return errors

    def _warnings(self):
        """ When extracting from a different set of micrographs, the particles
        take the optics groups of that set. Warn if it does not agree with the
        set the coordinates were picked on, since that silently changes (or
        drops) the optics group assignment of the output particles.
        """
        warnings = []

        # Re-extracted particles keep their own optics groups
        if self._fromParticles() or not self._micsOther():
            return warnings

        coordMics = self.getCoords().getMicrographs()
        otherMics = self.inputMicrographs.get()

        if coordMics is None or otherMics is None:
            return warnings

        def _groupNames(micSet):
            return {og.rlnOpticsGroup:
                    getattr(og, 'rlnOpticsGroupName',
                            'optics_group_%d' % og.rlnOpticsGroup)
                    for og in OpticsGroups.fromImages(micSet)}

        def _assignments(micSet):
            return {mic.getMicName():
                    mic.getAttributeValue('_rlnOpticsGroup', 1)
                    for mic in micSet if mic.getMicName()}

        def _format(names):
            return ', '.join('%d=%s' % (n, names[n]) for n in sorted(names))

        pickNames = _groupNames(coordMics)
        otherNames = _groupNames(otherMics)

        if pickNames != otherNames:
            warnings.append("The micrographs used for picking and the ones "
                            "selected to extract from do not declare the same "
                            "optics groups:\n"
                            "  - used for picking: %s\n"
                            "  - extracting from: %s"
                            % (_format(pickNames), _format(otherNames)))

        # Comparing the assignment micrograph by micrograph is only
        # meaningful if at least one of the sets has several groups
        if max(len(pickNames), len(otherNames)) > 1:
            pickAssign = _assignments(coordMics)
            otherAssign = _assignments(otherMics)
            common = set(pickAssign).intersection(otherAssign)
            changed = sorted(micName for micName in common
                             if pickAssign[micName] != otherAssign[micName])

            if changed:
                warnings.append("%d out of %d micrographs present in both sets "
                                "are assigned to a different optics group, "
                                "e.g. %s."
                                % (len(changed), len(common),
                                   ', '.join(changed[:3])))

        if warnings:
            warnings.append("The extracted particles will take the optics "
                            "groups of the micrographs selected to extract "
                            "from.")

        return warnings

    def _citations(self):
        return ['Scheres2012b']

    def _summary(self):
        summary = list()
        if self._fromParticles():
            summary.append("Extracted from particles")
        else:
            summary.append("Micrographs source: %s"
                           % self.getEnumText("downsampleType"))
        if self._mustApplyShifts():
            summary.append("The shifts of the input have been applied")

        summary.append("Particle box size: *%d* px" % self.boxSize)

        if self.doRescale:
            summary.append("Rescaled box size: *%d* px" % self.rescaledSize)

        if not hasattr(self, 'outputParticles'):
            summary.append("Output images not ready yet.")
        else:
            summary.append("Particles extracted: *%d*" %
                           self.outputParticles.getSize())
            if self._fromParticles():
                missing = (self.inputCoordinates.get().getSize() -
                           self.outputParticles.getSize())
                if missing:
                    summary.append("Input particles discarded: *%d*" % missing)

        return summary

    def _methods(self):
        methodsMsgs = []

        if self.getStatus() == STATUS_FINISHED:
            msg = ("A total of %d particles of size %d were extracted"
                   % (self.getOutput().getSize(), self.boxSize))

            if self._micsOther():
                msg += (" from another set of micrographs: %s"
                        % self.getObjectTag('inputMicrographs'))

            msg += " using coordinates %s" % self.getObjectTag('inputCoordinates')
            msg += self.methodsVar.get('')
            methodsMsgs.append(msg)

            if self.doInvert:
                methodsMsgs.append("Inverted contrast on images.")
            if self._doDownsample():
                methodsMsgs.append("Particles downsampled by a factor of %0.2f."
                                   % self._getDownFactor())

        return methodsMsgs

    # -------------------------- UTILS functions ------------------------------
    def _setupBasicProperties(self):
        # Set sampling rate (before and after doDownsample) and inputMics
        # according to micsSource type
        inputCoords = self.getCoords()
        self.samplingInput = inputCoords.getMicrographs().getSamplingRate()
        self.samplingMics = self.getInputMicrographs().getSamplingRate()
        self.samplingFactor = float(self.samplingMics / self.samplingInput)

        scale = self.getScaleFactor()
        self.debug("Scale: %f" % scale)
        if self.notOne(scale):
            # If we need to scale the box, then we need to scale the coordinates
            getPos = lambda coord: (int(coord.getX() * scale),
                                    int(coord.getY() * scale))
        else:
            getPos = lambda coord: coord.getPosition()
        # Store the function to be used for scaling coordinates
        if self._mustApplyShifts():
            self._getPos = lambda coord: tuple(
                int(round(c)) for c in self._getRealPos(coord))
        else:
            self._getPos = getPos

    def _getRealPos(self, coord):
        """ Position after applying the shifts, before rounding it. """
        scale = self.getScaleFactor()
        return ((coord.getX() - coord.xFrac.get()) * scale,
                (coord.getY() - coord.yFrac.get()) * scale)

    def _discardEdgeCoords(self, mic, coordList):
        """ Drop the coordinates whose box does not fit entirely inside the
        micrograph.

        relion keeps those and fills the part of the box that falls outside
        with the nearest pixels inside it, so the particle comes out with
        lines smeared along that edge, and there is no option to ask it not
        to. _getPos already carries the coordinates to the pixels of the
        micrographs being extracted from, which is the scale the box size is
        given in.
        """
        xDim, yDim, _ = mic.getDim()
        half = int(self.boxSize) / 2.

        def fits(coord):
            x, y = self._getPos(coord)
            return half <= x <= xDim - half and half <= y <= yDim - half

        kept = [coord for coord in coordList if fits(coord)]
        discarded = len(coordList) - len(kept)

        if discarded:
            self.info("%s: %d of %d coordinates are closer than %d px to the "
                      "edge, discarded."
                      % (mic.getMicName(), discarded, len(coordList),
                         int(half)))

        return kept

    def _getExtractArgs(self):
        # The following parameters are executing 'relion_preprocess' to
        # extract the particles of a given micrographs
        # The following is assumed:
        # - relion_preprocess will be executed from the protocol workingDir
        # - the micrographs (or links) and coordinate files will be in 'extra'
        # - coordinate files have the 'coords.star' suffix
        return [' --coord_dir "." --coord_suffix .coords.star'
                + self._getCommonArgs()]

    def _getCommonArgs(self):
        """ Arguments that do not depend on the type of input. """
        params = ' --part_dir "." --extract '
        params += ' --extract_size %d' % self.boxSize

        if self.saveFloat16:
            params += " --float16 "

        if self.backDiameter <= 0:
            diameter = self.boxSize.get() * 0.75
        else:
            diameter = self.backDiameter.get()

        params += ' --bg_radius %d' % int(diameter/(2 * self._getDownFactor()))

        if self.doInvert:
            params += ' --invert_contrast'

        if self.doNormalize:
            params += ' --norm'

        if self._doDownsample():
            params += ' --scale %d' % self.rescaledSize

        if self.stddevWhiteDust > 0:
            params += ' --white_dust %0.3f' % self.stddevWhiteDust

        if self.stddevBlackDust > 0:
            params += ' --black_dust %0.3f' % self.stddevBlackDust

        return params

    # ---------------- Extracting from particles ------------------------------
    def _fromParticles(self):
        """ The type of the input tells what to do. """
        return isinstance(self.inputCoordinates.get(), SetOfParticles)

    def _hasShifts(self):
        """ True if the input has shifts that could be applied. """
        inputSet = self.inputCoordinates.get()

        if inputSet is None:
            return False
        elif self._fromParticles():
            return inputSet.hasAlignment()

        first = inputSet.getFirstItem()
        return first is not None and self._hasFractions(first)

    def _mustApplyShifts(self):
        """ If there are no shifts the param is hidden, whatever it says. """
        return self.applyShifts.get() and self._hasShifts()

    @staticmethod
    def _hasFractions(coord):
        """ When 'extract coordinates' applies the shifts of the particles, it
        leaves here how far the coordinate is from the real position, since
        the coordinates are integers. """
        return hasattr(coord, 'xFrac') and hasattr(coord, 'yFrac')

    @staticmethod
    def _setFractions(coord, x, y):
        coord.xFrac = Float(x)
        coord.yFrac = Float(y)

    def _getMicMatcher(self):
        """ Return a function to get the input micrograph of a coordinate:
        by name, or by name without folder and extension if that is enough to
        tell them apart. The id is the last resort, only for coordinates
        without a name, since ids are not the same from one set to another.
        """
        byId, byName, byRoot = {}, {}, defaultdict(list)

        def _root(micName):
            return pwutils.removeExt(os.path.basename(micName))

        for item in self.getInputMicrographs():
            mic = item.clone()
            byId[mic.getObjId()] = mic
            if mic.getMicName():
                byName[mic.getMicName()] = mic
                byRoot[_root(mic.getMicName())].append(mic)

        def _match(coord):
            micName = coord.getMicName()
            if not micName:
                return byId.get(coord.getMicId(), None)
            if micName in byName:
                return byName[micName]
            found = byRoot.get(_root(micName), [])
            return found[0] if len(found) == 1 else None

        return _match

    def _getPickedPositions(self):
        """ Positions (in pixels of the input particles) of the coordinates
        that the input particles come from, by id.

        The coordinates of the particles are in their own pixels and rounded,
        so those of binned particles are several micrograph pixels off. The
        picked ones do not have that problem.
        """
        particles = self.inputCoordinates.get()
        coords = particles.getCoordinates()

        if coords is None or coords.getMicrographs() is None:
            return {}

        scale = (coords.getMicrographs().getSamplingRate() /
                 particles.getSamplingRate())

        return {c.getObjId(): (c.getMicName(), c.getX() * scale,
                               c.getY() * scale) for c in coords}

    def _findPositions(self):
        """ Find out where to extract each one of the input particles.

        Returns a dict with (micId, x, y) by particle id, in pixels of the
        input micrographs, and a dict with the micrographs needed, by id.
        """
        particles = self.inputCoordinates.get()
        scale = (particles.getSamplingRate() /
                 self.getInputMicrographs().getSamplingRate())
        half = int(self.boxSize) / 2.
        matchMic = self._getMicMatcher()
        picked = self._getPickedPositions()

        positions, mics, dims = {}, {}, {}
        notFound, outside = 0, 0

        for part in particles:
            coord = part.getCoordinate()
            mic = matchMic(coord) if coord is not None else None

            if mic is None:
                notFound += 1
                continue

            micId = mic.getObjId()
            x, y = coord.getPosition()
            pos = (int(round(x * scale)), int(round(y * scale)))

            # Use the picked position if it is this one before rounding
            name, xPicked, yPicked = picked.get(part.getObjId(), (None, 0, 0))
            if (name == coord.getMicName() and abs(xPicked - x) <= 1
                    and abs(yPicked - y) <= 1):
                # truncated, like when extracting from coordinates. The
                # epsilon is for 99.99999, that was 100 before scaling
                pos = (int(xPicked * scale + 1e-3), int(yPicked * scale + 1e-3))

            if micId not in mics:
                mics[micId] = mic
                dims[micId] = mic.getDim()

            if not all(-half < p < d + half for p, d in zip(pos, dims[micId])):
                outside += 1

            positions[part.getObjId()] = (micId, *pos)

        if not positions:
            raise ValueError("None of the input particles comes from the "
                             "input micrographs. They are matched by micName.")

        if outside:
            # relion would stop too, but not saying why
            raise ValueError("%d of %d input particles are out of their "
                             "micrographs. Check that these are the "
                             "micrographs they come from, and that the "
                             "coordinates of the particles are in pixels of "
                             "the particles (%0.3f A/px)."
                             % (outside, len(positions),
                                particles.getSamplingRate()))

        if notFound:
            self.warning("%d of %d input particles come from micrographs "
                         "that are not in the input, IGNORED."
                         % (notFound, particles.getSize()))

        return positions, mics

    def _readReextracted(self):
        """ Read what relion wrote. Returns a dict by particle id with:
        location, position (in micrograph pixels) and shifts (in A).
        """
        rows = {}
        half = int(self.boxSize) / 2.

        for item in self.getInputMicrographs():
            partsStar = self.__getMicFile(item, '_extract.star',
                                          folder=self._getTmpPath())
            if not os.path.exists(partsStar):
                continue  # no particles in this micrograph

            stackFile = self.__getMicFile(item, '.mrcs',
                                          folder=self._getTmpPath())
            endStackFile = self.__getMicFile(item, '.mrcs')
            if os.path.exists(stackFile):  # or moved, if this is a retry
                pwutils.moveFile(stackFile, endStackFile)

            dim = item.getDim() if self.doDiscardEdge else None

            for row in relion.convert.Table(fileName=partsStar):
                # relion has already applied the shifts here
                pos = float(row.rlnCoordinateX), float(row.rlnCoordinateY)
                if dim and not all(half <= p <= d - half
                                   for p, d in zip(pos, dim)):
                    continue

                idx, _ = relion.convert.relionToLocation(row.rlnImageName)
                shifts = (float(getattr(row, 'rlnOriginXAngst', 0)),
                          float(getattr(row, 'rlnOriginYAngst', 0)))
                rows[int(row.rlnImageId)] = ((idx, endStackFile), pos, shifts)

        return rows

    def readPartsFromMics(self, micList, outputParts):
        """ Read the particles extract for the given list of micrographs
        and update the outputParts set with new items.
        """
        relionToLocation = relion.convert.relionToLocation
        p = Particle()
        p._rlnOpticsGroup = Integer()
        acq = self.getInputMicrographs().getAcquisition()
        # JMRT: Ideally I would like to disable the whole Acquisition for each
        #       particle row, but the SetOfImages will set it again.
        #       Another option could be to disable in the set, but then in
        #       streaming, other protocols might get the wrong optics info
        pAcq = Acquisition(magnification=acq.getMagnification(),
                           voltage=acq.getVoltage(),
                           amplitudeContrast=acq.getAmplitudeContrast(),
                           sphericalAberration=acq.getSphericalAberration())
        p.setAcquisition(pAcq)

        tmp = self._getTmpPath()
        extra = self._getExtraPath()
        applyShifts = self._mustApplyShifts()

        for mic in micList:
            posSet = set()
            coordDict = {self._getPos(c): c
                         for c in self.coordDict[mic.getObjId()]}
            del self.coordDict[mic.getObjId()]

            if not coordDict:
                continue  # all of them were at the edge

            ogNumber = mic.getAttributeValue('_rlnOpticsGroup', 1)

            partsStar = self.__getMicFile(mic, '_extract.star', folder=tmp)
            partsTable = relion.convert.Table(fileName=partsStar)
            stackFile = self.__getMicFile(mic, '.mrcs', folder=tmp)
            endStackFile = self.__getMicFile(mic, '.mrcs', folder=extra)
            pwutils.moveFile(stackFile, endStackFile)

            for part in partsTable:
                pos = (int(float(part.rlnCoordinateX)),
                       int(float(part.rlnCoordinateY)))

                if pos in posSet:
                    self.warning(f"Duplicate coordinate at: {str(pos)}, IGNORED.")
                    coord = None
                else:
                    coord = coordDict.get(pos, None)

                if coord is not None:
                    # scale the coordinates according to particles dimension.
                    if applyShifts:
                        f = self._getDownFactor() if self._doDownsample() else 1
                        real = self._getRealPos(coord)
                        coord.setPosition(*(int(round(c / f)) for c in pos))
                        self._setFractions(coord, *((c - r) / f for c, r
                                                    in zip(pos, real)))
                    else:
                        coord.scale(self.getBoxScale())
                    p.copyObjId(coord)
                    idx, _ = relionToLocation(part.rlnImageName)
                    p.setLocation(idx, endStackFile)
                    p.setCoordinate(coord)
                    p.setMicId(mic.getObjId())
                    p.setCTF(mic.getCTF())
                    p._rlnOpticsGroup.set(ogNumber)
                    outputParts.append(p)
                    posSet.add(pos)

            # The output is built from the STAR file relion wrote, so a row
            # that is not there is a particle that is not in the output.
            # relion does not drop particles at the edge: a box sticking out
            # of the micrograph is filled with the nearest pixels inside
            # (preprocessing.cpp, "this will create lines at the edges,
            # rather than zeros"), and a coordinate fully outside aborts the
            # job. So this should be zero, and saying so when it is not
            # beats discovering it by comparing set sizes by hand.
            missing = len(coordDict) - len(posSet)
            if missing:
                self.info("%s: %d of %d coordinates came back from relion, "
                          "%d did not."
                          % (mic.getMicName(), len(posSet), len(coordDict),
                             missing))

    def _updateOutputSet(self, outputName, outputSet,
                         state=Set.STREAM_OPEN):
        """ Redefine this method to update optics info. """

        first = getattr(self, '_firstUpdate', True)

        if first:
            og = OpticsGroups.fromImages(outputSet)
            og.updateAll(rlnImagePixelSize=self._getNewSampling(),
                         rlnImageSize=self.getNewImgSize())
            og.toImages(outputSet)

        ProtExtractParticles._updateOutputSet(self, outputName, outputSet,
                                              state=state)
        self._firstUpdate = False

    def _micsOther(self):
        """ Return True if other micrographs are used for extract. """
        return self._fromParticles() or self.downsampleType == OTHER

    def _getDownFactor(self):
        if self.doRescale:
            return float(self.boxSize.get()) / self.rescaledSize.get()
        return 1

    def _doDownsample(self):
        return self.doRescale and self.rescaledSize != self.boxSize

    def notOne(self, value):
        return abs(value - 1) > 0.0001

    def _getNewSampling(self):
        newSampling = self.getInputMicrographs().getSamplingRate()

        if self._doDownsample():
            # Set new sampling, it should be the input sampling of the used
            # micrographs multiplied by the downFactor
            newSampling *= self._getDownFactor()

        return newSampling

    def getInputMicrographs(self):
        """ Return the micrographs associated to the SetOfCoordinates or
        Other micrographs. """
        if self._fromParticles():
            return self.inputMicrographs.get()
        elif not self._micsOther():
            return self.inputCoordinates.get().getMicrographs()
        else:
            return self.inputMicrographs.get()

    def getCoords(self):
        return self.inputCoordinates.get()

    def getOutput(self):
        if (self.hasAttribute('outputParticles') and
                self.outputParticles.hasValue()):
            return self.outputParticles
        else:
            return None

    def getCoordSampling(self):
        return

    def getScaleFactor(self):
        """ Returns the scaling factor that needs to be applied to the input
        coordinates to adapt for the input micrographs.
        """
        coordsSampling = self.getCoords().getMicrographs().getSamplingRate()
        micsSampling = self.getInputMicrographs().getSamplingRate()
        return coordsSampling / micsSampling

    def getBoxScale(self):
        """ Computing the sampling factor between input and output.
        We should take into account the differences in sampling rate between
        micrographs used for picking and the ones used for extraction.
        The downsampling factor could also affect the resulting scale.
        """
        f = self.getScaleFactor()
        return f / self._getDownFactor() if self._doDownsample() else f

    def getNewImgSize(self):
        return int(self.rescaledSize if self._doDownsample() else self.boxSize)

    def _getOutputImgMd(self):
        return self._getPath('images.xmd')

    def __getMicFile(self, mic, ext, folder=None):
        """ Return a filename based on the micrograph.
        The filename will be located in the extra folder and with
        the given extension.
        """
        fileName = 'mic_%06d%s' % (mic.getObjId(), ext)
        dirName = folder or self._getExtraPath()
        return os.path.join(dirName, fileName)

    def _useCTF(self):
        return not self._fromParticles() and self.ctfRelations.hasValue()

    def _getMicStarFile(self, mic):
        return self.__getMicFile(mic, '.star')

    def _getMicStackFile(self, mic):
        return self.__getMicFile(mic, '.mrcs')

    def _getMicParticlesStar(self, micList):
        """ Return the star files with the particles for this micrographs. """
        return self._getMicsStar(micList).replace('.star', '_particles.star')

    def _getMicPos(self, mic):
        """ Return the corresponding .pos file for a given micrograph. """
        return self.__getMicFile(mic, ".coords.star", folder=self._getTmpPath())

    def _getMicsStar(self, micList):
        return 'micrographs_%05d-%05d.star' % (micList[0].getObjId(),
                                               micList[-1].getObjId())

    def _isStreamOpen(self):
        if self._fromParticles():
            return False  # not supported, see _validate()

        if self._useCTF():
            ctfStreamOpen = self.ctfRelations.get().isStreamOpen()
        else:
            ctfStreamOpen = False

        return (self.getInputMicrographs().isStreamOpen() or
                ctfStreamOpen or self.getCoords().isStreamOpen())
