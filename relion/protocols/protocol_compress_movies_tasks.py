# ******************************************************************************
# *
# * Authors:     J.M. De la Rosa Trevin (delarosatrevin@gmail.com) [1]
# *
# * [1] St.Jude Children's Research Hospital, Memphis, TN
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
# ******************************************************************************

import os
import time
import traceback
from datetime import datetime

from emtools.utils import Timer, Pretty
from emtools.jobs import Pipeline
from emtools.pwx import BatchManager
from emtools.metadata import StarFile, Table

from pyworkflow import SCIPION_DEBUG_NOCLEAN
import pyworkflow.protocol.params as params
import pyworkflow.object as pwobj
import pyworkflow.utils as pwutils
from pyworkflow.constants import BETA
from pwem.protocols import ProtProcessMovies
from pwem.objects import MovieAlignment, ImageDim, FramesRange
from pyworkflow.protocol import STEPS_SERIAL

from .protocol_streaming_base import RelionStreamingBase


class ProtRelionCompressMoviesTasks(RelionStreamingBase, ProtProcessMovies):
    """
    Using *relion_convert_to_tiff* to compress a set of movies.
    """
    _label = 'compress movies (tasks)'
    _devStatus = BETA
    # We don't need parallelization at the steps level
    # we will use Pipeline/Tasks
    stepsExecutionMode = STEPS_SERIAL

    def __init__(self, **kwargs):
        ProtProcessMovies.__init__(self, **kwargs)
        self.isEER = False

    def _getConvertExtension(self, filename):
        """ Check whether it is needed to convert to .mrc or not """
        ext = pwutils.getExt(filename).lower()
        return None if ext in ['.mrc', '.mrcs', '.tiff',
                               '.tif', '.eer', '.gain'] else 'mrc'

    # -------------------------- DEFINE param functions -----------------------
    def _defineParams(self, form):
        ProtProcessMovies._defineParams(self, form)

        form.addParam('inputGainProt', params.PointerParam,
                      allowsNull=True,
                      pointerClass='ProtRelionCompressEstimateGain',
                      label='Input gain estimation protocol (optional)',
                      help='Provide an estimate gain reference protocol '
                           'from where the gain file will be taken.')

        group = form.addGroup("TIFF Options")
        group.addParam('compression', params.EnumParam, default=1,
                       choices=['none', 'auto', 'zip', 'lzw'],
                       label='Compression type')
        group.addParam('deflateLevel', params.IntParam, default=6,
                       label='Deflate level',
                       help="deflate level. 1 (fast) "
                            "to 9 (slowest but best compression)")

        form.addSection("EER")
        form.addParam('eerGroup', params.IntParam, default=32,
                      label='EER fractionation',
                      help="The number of hardware frames to group into one "
                           "fraction. This option is relevant only for Falcon "
                           "movies in the EER format. Fractionate such "
                           "that each fraction has about 0.5 to 1.25 e/A2.")
        form.addParam('eerSampling', params.EnumParam, default=0,
                      choices=['1x', '2x'],
                      display=params.EnumParam.DISPLAY_HLIST,
                      label='EER upsampling',
                      help="EER upsampling (1 = 4K or 2 = 8K). See "
                           "https://relion.readthedocs.io/en/latest/Reference/MovieCompression.html")

        form.addParallelSection(threads=4, mpi=0)

        self._defineStreamingParams(form)
        # Make default 1 minute for sleeping when no new input movies
        form.getParam('streamingSleepOnWait').setDefault(30)

    # We are not using the steps mechanism for parallelism from Scipion
    def _stepsCheck(self):
        pass

    @classmethod
    def worksInStreaming(cls):
        return True
    # --------------------------- STEPS functions ------------------------------

    def _insertAllSteps(self):
        self.samplingRate = self.inputMovies.get().getSamplingRate()
        # A new timestamp every launch: a finished step pyworkflow would
        # not run again, and Continue has to look at the input once more.
        self._insertFunctionStep(self._processAllMoviesStep,
                                 str(datetime.now()), needsGPU=False)

    def _linkGain(self):
        gainFile = None
        inputGain = None

        if self.inputGainProt.get():
            inputGainProt = self.inputGainProt.get()
            inputGainProt._createFilenameTemplates()
            inputGainBin = inputGainProt._getFileName("output_gain")
            inputGainMrc = inputGainProt._getFileName("output_gain_mrc")
            inputDefects = inputGainProt._getFileName("output_gain_extra")

            if os.path.exists(inputGainMrc):
                inputGain = inputGainMrc
                gainBase = os.path.basename(inputGain)
                gainFile = self._getPath(gainBase)
            elif os.path.exists(inputGainBin):  # .bin gain files
                inputGain = inputGainBin
                gainBase = os.path.basename(inputGain)
                gainFile = self._getPath(gainBase)
                pwutils.createLink(inputDefects,
                                   gainFile.replace('.bin', '_reliablity.bin'))

        elif gainFn := self.inputMovies.get().getGain():
            inputGain = gainFn
            gainBase = os.path.basename(gainFn)
            gainFile = self._getPath(gainBase)

        if inputGain and os.path.exists(inputGain) and not os.path.exists(gainFile):
            pwutils.createLink(inputGain, gainFile)

        return gainFile

    def _iterInputMovies(self, moviesSet, label,
                         blacklist=None, waitSecs=60):
        """Yield the movies added since the last poll.

        Discovery is by id watermark: each poll queries the ids above it
        and loads only those, so the cost follows what just arrived
        instead of everything the stream has produced. It also means no
        filesystem mtime decides whether the input changed: the Set
        itself answers that.
        """
        seenIds = self._getOutputIdSet(blacklist)
        seenIds.discard(None)

        if seenIds:
            self.info("Existing output: %d %s" % (len(seenIds), label))
        else:
            self.info("No output %s." % label)

        # Start past what the output already accounts for, and pick up
        # anything below that which was never processed.
        watermark, gapIds = self._resumeWatermarkWithGaps(moviesSet, seenIds)
        self._lastInputId = watermark

        while True:
            # Compression is the expensive part and this generator is what
            # feeds it. Once the output can no longer be written, or the
            # run has been aborted, every further batch is compressed and
            # thrown away - and the failure would only surface when the
            # producer finally closes, hours later on a long acquisition.
            if self._streamingMustStop() or self._mustStopFeeding():
                break

            newMovies, producerClosed, terminalConsistent = (
                self._discoverNewInputItems(moviesSet, '_lastInputId',
                                            seenIds))

            if gapIds:
                newMovies = (self._loadLogicalSetItemsByIds(moviesSet, gapIds)
                             + newMovies)
                gapIds = set()

            for item in newMovies:
                itemId = item.getObjId()

                if itemId in seenIds:
                    continue

                if itemId is not None:
                    seenIds.add(itemId)

                yield item

            if producerClosed and terminalConsistent:
                break

            # Never spin: a zero wait used to mean "poll as fast as the CPU
            # allows", which pinned a core for the whole run.
            time.sleep(waitSecs if waitSecs else 1)

        self.info("No more %s, stream closed. Total: %d"
                  % (label, len(seenIds)))

    def _processAllMoviesStep(self, when=None):
        self.info("Relion version:")
        self._runProgram('--version')

        inputMovies = self.inputMovies.get()
        outputMovies = getattr(self, 'outputMovies', None)
        moviesIter = self._iterInputMovies(
            inputMovies,
            'movies',
            blacklist=outputMovies,
            waitSecs=self.streamingSleepOnWait.get())
        batchMgr = BatchManager(self.streamingBatchSize.get(), moviesIter,
                                self._getTmpPath())

        self._outputMovies = outputMovies
        self._gainFile = self._linkGain()

        pipe = Pipeline()
        g = pipe.addGenerator(batchMgr.generate)
        outputQueue = None
        for i in range(self.numberOfThreads.get()):
            proc = pipe.addProcessor(g.outputQueue, self._processBatch,
                                     outputQueue=outputQueue)
            outputQueue = proc.outputQueue

        self._startBatchBookkeeping()
        pipe.addProcessor(outputQueue, self._handleProcessedBatch)
        pipe.run()

        # Fails before closing the output when the output could not be
        # saved or no movie at all could be compressed.
        self._finishCompression(self._outputMovies)

        if self._outputMovies is None:
            # The producer closed without ever sending a movie. There is
            # nothing to close, and whatever comes next is waiting for an
            # output that closes - so publish the empty one and close it.
            self._outputMovies = self._createSetOfMovies()
            self._outputMovies.copyInfo(self.inputMovies.get())

        self._updateOutputSet('outputMovies', self._outputMovies,
                              pwobj.Set.STREAM_CLOSED)

    # ------------------------- batch bookkeeping -------------------------
    def _startBatchBookkeeping(self):
        # Kept on the protocol so the input generator can see them.
        self._failedCompressions = []
        self._outputWriteFailures = []

    def _mustStopFeeding(self):
        """Once the output cannot be saved, every further batch would be
        compressed and thrown away; a batch that failed to compress only
        loses its own movies."""
        return bool(getattr(self, '_outputWriteFailures', None))

    def _handleProcessedBatch(self, batch):
        """Publish a compressed batch; a failed one is left out.

        Its movies never reach the output, so a Continue compresses them
        again (discovery restarts from what the output holds).
        emtools.jobs.Pipeline's TaskGenerator.run() has no exception
        boundary of its own: an uncaught exception here would die silently
        in this worker thread and skip notifyGeneratorEnds(), leaving every
        downstream node waiting forever. This must never raise.
        """
        if batch.get('error'):
            self._failedCompressions.append(batch)
            return batch

        try:
            self._outputFromBatch(batch)
        except Exception as e:
            batch['error'] = str(e)
            self._outputWriteFailures.append(batch)
            self.error(
                "ERROR: updating output movies failed for batch %s. "
                "--> %s\n" % (batch.get('id'), e)
            )
            traceback.print_exc()

        return batch

    def _finishCompression(self, outputMovies):
        """Fail when the output could not be saved or no movie at all
        could be compressed; otherwise only report the failed batches."""
        if getattr(self, '_outputWriteFailures', None):
            raise RuntimeError("The compressed movies of one or more "
                               "streaming batches could not be saved to the "
                               "output; see the errors above.")

        failed = getattr(self, '_failedCompressions', None)

        if not failed:
            return

        if outputMovies is None or outputMovies.getSize() == 0:
            raise RuntimeError("Compression failed for every movie (%d "
                               "batch(es) failed); see the errors above. "
                               "Continue compresses them again." % len(failed))

        self.warning("Compression failed for %d batch(es); their movies are "
                     "left out and a Continue compresses them again."
                     % len(failed))

    def _getOutputMovieFn(self, movie):
        """Where a compressed movie is published: under its own name."""
        tifName = pwutils.replaceExt(os.path.basename(movie.getFileName()),
                                     'tif')

        return self._outputFileName(movie, tifName,
                                    getattr(self, 'outputMovies', None))

    def _getBatchMovieName(self, movie, ext=None):
        """Name this movie takes inside its batch, and as its output.

        Every movie of a batch is linked into one folder and listed in
        one star file, and relion names its output after each input. Two
        movies whose files share a basename would collide there, so inside
        the batch the id keeps them apart; the published file keeps the
        movie's own name (see _getOutputMovieFn).
        """
        baseName = os.path.basename(movie.getFileName())

        if ext is not None:
            baseName = pwutils.replaceExt(baseName, ext)

        return self._itemScopedName(movie, baseName)

    def _cleanBatchFolder(self, batchPath):
        """Remove a batch folder without going through a shell.

        Building a shell command out of the path means a project living
        under a directory with a space in its name deletes whatever the
        shell reads as a second argument instead. Only ever touch what is
        inside this run's own working directory.
        """
        workspace = os.path.realpath(self._getTmpPath())
        target = os.path.realpath(batchPath)

        if target == workspace or not target.startswith(workspace + os.sep):
            self.warning("Refusing to remove %s: it is not a batch folder "
                         "inside this run's working directory." % batchPath)
            return

        pwutils.cleanPath(target)

    def _processBatch(self, batch):
        try:
            self.info(pwutils.cyanStr(f">>> Processing batch {batch['path']}"))
            batchPath = batch['path']
            starFn = os.path.join(batchPath, 'movies.star')
            with StarFile(starFn, 'w') as sf:
                t = Table(['rlnMicrographMovieName'])
                for movie in batch['items']:
                    fn = movie.getFileName()
                    bn = self._getBatchMovieName(movie)
                    pwutils.createLink(fn, os.path.join(batchPath, bn))
                    t.addRowValues(bn)
                sf.writeTable('movies', t)

            # Built per batch: whether the movies are EER is known from them.
            self.isEER = self._isEERMovie(batch['items'][0])
            self._runProgram(self._getCmd(), cwd=batch['path'])

            # Check resulting files and update movies
            for movie in batch['items']:
                fn = movie.getFileName()
                tifBn = self._getBatchMovieName(movie, 'tif')
                outputFn = os.path.join(batchPath, tifBn)
                dstFn = self._getOutputMovieFn(movie)
                if os.path.exists(outputFn):
                    pwutils.moveFile(outputFn, dstFn)
                    movie.setFileName(dstFn)
                else:
                    raise RuntimeError(
                        "Missing TIFF output for movie %s: %s"
                        % (fn, outputFn)
                    )

            gain = 'gain-reference.mrc'
            outputGain = os.path.join(batchPath, gain)
            newGain = self._getExtraPath(gain)
            if os.path.exists(outputGain) and not os.path.exists(newGain):
                pwutils.moveFile(outputGain, newGain)

            # Clean batch folder if not in debug mode
            if not pwutils.envVarOn(SCIPION_DEBUG_NOCLEAN):
                self._cleanBatchFolder(batchPath)

        except Exception as e:
            eStr = str(e)
            self.error("ERROR: relion_convert_to_tiff has failed for batch %s. --> %s\n"
                       % (batch['id'], eStr))
            batch['error'] = eStr
            traceback.print_exc()

        return batch

    def _outputFromBatch(self, batch):
        if batch.get('error'):
            return

        # First time we are running this function for this execution
        firstOutput = False

        if self._outputMovies is None:
            outputMovies = getattr(self, 'outputMovies', None)
            if outputMovies is None:  # there is no previous output
                outputMovies = self._createSetOfMovies()
                outputMovies.setStreamState(pwobj.Set.STREAM_OPEN)
                outputMovies.copyInfo(self.inputMovies.get())
                m = batch['items'][0]
                dim = m.getDim()
                outputMovies.setDim(dim)  # Clear image dim
                framesRange = [1, dim[2], 1]
                acq = outputMovies.getAcquisition()
                # The input movies' acquisition may not carry a dose per
                # frame at all (e.g. an import that didn't set it) - only
                # regroup it into the EER-fractionated dose when it is
                # actually known, instead of crashing on None * int or
                # fabricating a fake 0.0 dose that downstream protocols
                # would then treat as "dose is known and is zero".
                dosePerFrame = acq.getDosePerFrame()
                if dosePerFrame is not None:
                    acq.setDosePerFrame(dosePerFrame * self.eerGroup.get())
                outputMovies.setFramesRange(framesRange)
                outputGain = self._getExtraPath('gain-reference.mrc')
                if os.path.exists(outputGain):
                    outputMovies.setGain(outputGain)
                firstOutput = True
            else:
                outputMovies.loadAllProperties()

            self._outputMovies = outputMovies
        else:
            outputMovies = self._outputMovies

        outputMovies.enableAppend()
        acq = outputMovies.getAcquisition()
        framesRange = outputMovies.getFramesRange()

        for movie in batch['items']:
            if movie.getFileName():
                # Fix acq and frames range based on grouping and new dose
                movie.setAcquisition(acq)
                movie.setFramesRange(framesRange)
                self._outputMovies.append(movie)

        self._updateOutputSet('outputMovies', outputMovies,
                              pwobj.Set.STREAM_OPEN)
        if firstOutput:
            self._defineSourceRelation(self.inputMovies, outputMovies)

    def _processMovie(self, movie):
        raise Exception("Not processing individual movies.")

    # --------------------------- INFO functions ------------------------------
    def _summary(self):
        summary = ["Movies compressed by relion_convert_to_tiff, "
                   "compression type: %s" % self.getEnumText('compression')]

        output = getattr(self, 'outputMovies', None)
        inputMovies = self.inputMovies.get()

        if (output is not None and inputMovies is not None
                and self.isFinished() and inputMovies.isStreamClosed()):
            failed = (self._getOutputIdSet(inputMovies)
                      - self._getOutputIdSet(output))
            self._addFailedSummary(summary, failed, inputMovies, "movies")

        return summary

    def _citations(self):
        return ['Zivanov2019']

    def _validate(self):
        errors = []
        firstMovie = self.inputMovies.get().getFirstItem()

        # A streaming input can still be empty when validation runs, and
        # validation runs before the steps are even inserted.
        self.isEER = (firstMovie is not None
                      and pwutils.getExt(firstMovie.getFileName()) == ".eer")

        errors.extend(ProtProcessMovies._validate(self))

        return errors

    def _warnings(self):
        warnings = []
        if self.isEER:
            warnings.append("Note that after compression into TIFF the "
                            "original EER gain reference should be inverted.")

        return warnings

    # --------------------------- UTILS functions -----------------------------
    def _getCmd(self):
        """ Set return a command string that will be used for each batch. """
        compression = self.getEnumText('compression')
        cmd = " --i movies.star --o ./ "
        cmd += " --compression %s" % compression

        # TODO: Check if deflateLevel is only valid for zip (deflate)
        if compression == 'zip':  # deflate
            cmd += " --deflate_level %d" % self.deflateLevel

        # Gain file is expected at the run working folder
        # so, two levels up from tmp batch folder
        if self._gainFile:
            cmd += " --gain ../../" + os.path.basename(self._gainFile)

        if self.isEER:
            cmd += " --eer_grouping %d" % self.eerGroup
            cmd += " --eer_upsampling %d" % (self.eerSampling.get() + 1)

        return cmd

    def _runProgram(self, cmd, **kwargs):
        # We are using Scipion parallelization in batches, so not using MPI here
        self.runJob('relion_convert_to_tiff', cmd, numberOfMpi=1, **kwargs)
