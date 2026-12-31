# **************************************************************************
# *
# * Cost of one streaming poll in the Relion SPA protocols.
# *
# **************************************************************************

"""A poll must cost what just arrived, not everything seen so far.

These protocols run for as long as their producer does and their input
Sets keep growing, so anything done per poll over every item seen makes
them slower the longer they run - exactly when there is most data.
"""

import os
import tempfile
import unittest

from relion.protocols.protocol_autopick import ProtRelionAutopickBase
from relion.protocols.protocol_streaming_base import RelionStreamingBase

from .logical_set_fakes import LogicalSetFake


class _Movie:
    def __init__(self, objId):
        self._objId = objId

    def getObjId(self):
        return self._objId

    def getMicName(self):
        return "mic_%03d" % self._objId

    def clone(self):
        return _Movie(self._objId)


class _Harness(RelionStreamingBase):
    def __init__(self):
        self._lastInputId = 0

    def debug(self, *args, **kwargs):
        pass


class _StaleCloseSet(LogicalSetFake):
    """Its closed flag only becomes visible after a reload."""

    def __init__(self, items, closedAfterReloads=2):
        super().__init__(items, streamClosed=False)
        self.closedAfterReloads = closedAfterReloads

    def loadAllProperties(self):
        super().loadAllProperties()

        if self.reloads >= self.closedAfterReloads:
            self._streamClosed = True


def _items(firstId, count):
    return [_Movie(objId) for objId in range(firstId, firstId + count)]


class TestRelionStreamingPollCost(unittest.TestCase):
    def testPollOnlyHydratesWhatJustArrived(self):
        inputSet = LogicalSetFake(_items(1, 500))
        protocol = _Harness()
        known = set()

        items, _, _ = protocol._discoverNewInputItems(
            inputSet, '_lastInputId', known)
        known.update(item.getObjId() for item in items)

        self.assertEqual(500, len(items))
        self.assertEqual(500, inputSet.hydratedItems)

        inputSet.addItems(_items(501, 3))
        hydratedBefore = inputSet.hydratedItems

        items, _, _ = protocol._discoverNewInputItems(
            inputSet, '_lastInputId', known)

        self.assertEqual(3, len(items))
        self.assertEqual(3, inputSet.hydratedItems - hydratedBefore)
        self.assertEqual(0, inputSet.fullScans)

    def testIdlePollHydratesNothingAtAll(self):
        inputSet = LogicalSetFake(_items(1, 500))
        protocol = _Harness()
        known = set()

        items, _, _ = protocol._discoverNewInputItems(
            inputSet, '_lastInputId', known)
        known.update(item.getObjId() for item in items)
        hydratedBefore = inputSet.hydratedItems

        protocol._discoverNewInputItems(inputSet, '_lastInputId', known)

        self.assertEqual(hydratedBefore, inputSet.hydratedItems)

    def testStreamClosingIsSeenEvenWhenNothingNewArrives(self):
        # isStreamClosed() reads a Set property, so a poll that skipped the
        # reload would never notice the producer closing and would spin
        # forever.
        inputSet = _StaleCloseSet(_items(1, 2))
        protocol = _Harness()
        known = set()

        _, producerClosed, _ = protocol._discoverNewInputItems(
            inputSet, '_lastInputId', known)
        self.assertFalse(producerClosed)

        known = {1, 2}
        _, producerClosed, _ = protocol._discoverNewInputItems(
            inputSet, '_lastInputId', known)
        self.assertTrue(producerClosed)

    def testEachInputStreamKeepsItsOwnWatermark(self):
        # A protocol watching coordinates, micrographs and CTFs must not
        # let one stream's progress hide another's new items.
        protocol = _Harness()

        self.assertIsNot(
            protocol._getKnownStreamIds('_lastMicId'),
            protocol._getKnownStreamIds('_lastCtfId'),
        )

        mics = LogicalSetFake(_items(1, 5), streamClosed=True)
        ctfs = LogicalSetFake(_items(1, 5), streamClosed=True)

        micItems, _, _ = protocol._discoverNewInputItems(
            mics, '_lastMicId', protocol._getKnownStreamIds('_lastMicId'))
        ctfItems, _, _ = protocol._discoverNewInputItems(
            ctfs, '_lastCtfId', protocol._getKnownStreamIds('_lastCtfId'))

        self.assertEqual(5, len(micItems))
        self.assertEqual(5, len(ctfItems))

    def testResumeStartsAboveWhatIsDoneButKeepsTheGaps(self):
        inputSet = LogicalSetFake(_items(1, 100))
        protocol = _Harness()

        # Everything was processed except item 42.
        processedIds = set(range(1, 101)) - {42}

        watermark, gapIds = protocol._resumeWatermarkWithGaps(
            inputSet, processedIds)

        self.assertEqual(100, watermark)
        self.assertEqual({42}, gapIds)
        self.assertEqual(0, inputSet.hydratedItems)

    def testStepGraphScanDoesNotReparseStepsItAlreadyRead(self):
        protocol = _Harness()

        parsed = []
        original = RelionStreamingBase._parseStepArgKeys

        def countingParse(step, dictField, keyType):
            parsed.append(step)
            return original(step, dictField, keyType)

        # A plain function, not staticmethod(): an instance attribute is
        # never bound, and a staticmethod object is only callable itself
        # from Python 3.10 on.
        protocol._parseStepArgKeys = countingParse
        protocol._steps = [_FinishedStep('["mic_%03d"]' % i)
                           for i in range(1, 201)]

        self.assertEqual(200, len(protocol._collectStepArgKeys(('pickStep',),
                                                               keyType=str)))
        self.assertEqual(200, len(parsed))

        protocol._steps.append(_FinishedStep('["mic_201"]'))

        self.assertEqual(201, len(protocol._collectStepArgKeys(('pickStep',),
                                                               keyType=str)))
        self.assertEqual(201, len(parsed))

    def testStepGraphScanReadsStepsRestoredOnResume(self):
        # Work finished before a Continue lives in _prevSteps; reading only
        # _steps would make it invisible and schedule it all over again.
        protocol = _Harness()
        protocol._steps = [_FinishedStep('["mic_002"]')]
        protocol._prevSteps = [_FinishedStep('["mic_001"]')]

        self.assertEqual(
            {"mic_001", "mic_002"},
            protocol._collectStepArgKeys(('pickStep',), keyType=str),
        )


class _FinishedStep:
    funcName = 'pickStep'

    def __init__(self, argsStr):
        self.argsStr = argsStr

    def isFinished(self):
        return True


if __name__ == "__main__":
    unittest.main()


class _Mic:
    def __init__(self, objId, micName):
        self._objId = objId
        self._micName = micName

    def getObjId(self):
        return self._objId

    def getMicName(self):
        return self._micName


class _CoordOutput(LogicalSetFake):
    def __init__(self, micIds):
        super().__init__([], streamClosed=False)
        self._micIds = list(micIds)

    def getSize(self):
        return len(self._micIds)

    def getUniqueValues(self, attributes, where=None):
        if attributes == '_micId':
            return list(self._micIds)

        return super().getUniqueValues(attributes, where=where)


class _NoSidecarPickingHarness(ProtRelionAutopickBase):
    """Fails loudly if completion is read from or written to a DONE file."""

    def __init__(self, steps, publishedMicIds):
        self.micDict = {mic.getMicName(): mic
                        for mic in (_Mic(1, "mic_001"), _Mic(2, "mic_002"))}
        self._steps = steps
        self.streamClosed = False
        self.published = []
        self.outputCoordinates = _CoordOutput(publishedMicIds)

    def _readDoneList(self):
        raise AssertionError("Completion must not be read from DONE/all.TXT.")

    def _writeDoneList(self, micList):
        raise AssertionError("Completion must not be written to DONE/all.TXT.")

    def _isMicDone(self, mic):
        raise AssertionError(
            "Completion must not depend on a per-micrograph DONE file.")

    def _updateOutputCoordSet(self, micList, streamMode):
        self.published.append([mic.getMicName() for mic in micList])
        return list(micList)

    def _failedPickingMicIds(self):
        return set()

    def _streamingSleepOnWait(self):
        pass

    def debug(self, *args, **kwargs):
        pass


class TestRelionCompletionWithoutSidecars(unittest.TestCase):
    def testPickingCompletionComesFromTheStepGraph(self):
        protocol = _NoSidecarPickingHarness(
            steps=[_FinishedPickStep('["mic_001", {}]')],
            publishedMicIds=[],
        )

        protocol._checkNewOutput()

        self.assertEqual([["mic_001"]], protocol.published)

    def testAlreadyPublishedMicrographIsNotPublishedTwice(self):
        protocol = _NoSidecarPickingHarness(
            steps=[_FinishedPickStep('["mic_001", {}]')],
            publishedMicIds=[1],
        )

        protocol._checkNewOutput()

        self.assertEqual([], protocol.published)


class _FinishedPickStep:
    funcName = 'pickMicrographStep'

    def __init__(self, argsStr):
        self.argsStr = argsStr

    def isFinished(self):
        return True


class _JoinStep:
    """Stands in for the createOutputStep scheduled with wait=True."""

    def __init__(self):
        self.status = 'waiting'

    def isWaiting(self):
        return self.status == 'waiting'

    def setStatus(self, value):
        self.status = value


class _FinishingPickingHarness(_NoSidecarPickingHarness):
    """Everything picked and published, with the stream closed."""

    def __init__(self):
        super().__init__(
            steps=[_FinishedPickStep('["mic_001", {}]'),
                   _FinishedPickStep('["mic_002", {}]')],
            publishedMicIds=[],
        )
        self.streamClosed = True
        self.joinStep = _JoinStep()
        self.streamStates = []

    def _getFirstJoinStep(self):
        return self.joinStep

    def _getExtraPath(self, *paths):
        return os.path.join(tempfile.gettempdir(), 'relion-finishing-%d' % id(self), *paths)

    def _updateStreamState(self, streamMode):
        self.streamStates.append(streamMode)


class TestRelionReleasesTheWaitingOutputStep(unittest.TestCase):
    """These protocols keep the classic lifecycle, so the output step is
    scheduled with wait=True and stays WAITING until _checkNewOutput puts
    it back to NEW. Forget that and the protocol hangs with its output
    complete - which is exactly what happened to a real autopick run."""

    def testFinishingReleasesTheWaitingOutputStep(self):
        protocol = _FinishingPickingHarness()

        protocol._checkNewOutput()

        self.assertTrue(protocol.finished)
        self.assertEqual(
            'new',
            protocol.joinStep.status,
            "A finished stream must release createOutputStep, or the "
            "protocol waits for ever with nothing left to do.",
        )

    def testOutputStepIsNotReleasedWhileTheStreamIsStillOpen(self):
        protocol = _FinishingPickingHarness()
        protocol.streamClosed = False

        protocol._checkNewOutput()

        self.assertFalse(protocol.finished)
        self.assertEqual('waiting', protocol.joinStep.status)


class _StuckClosedSet:
    """A producer that closed declaring more items than it ever shows.

    The declared size never comes down and the missing row never turns
    up: the view is terminally inconsistent, for good.
    """

    def __init__(self, declaredSize=100, visibleIds=None):
        self._declaredSize = declaredSize
        self._visibleIds = list(visibleIds if visibleIds is not None
                                else range(1, 100))

    def getSize(self):
        return self._declaredSize

    def isStreamClosed(self):
        return True

    def getUniqueValues(self, attributes, where=None):
        return list(self._visibleIds) if where is None else []

    def close(self):
        pass


class _TerminalStallHarness(RelionStreamingBase):
    """Reconciles a closed-but-inconsistent stream, poll after poll."""

    def __init__(self, activeWork=False):
        self._lastInputId = 0
        self._activeWork = activeWork

    def _hasActiveStreamingWork(self):
        return self._activeWork

    def poll(self, inputSet):
        return self._reconcileClosedStreamIds(inputSet, [], set(), True, '_lastInputId')


class TestTerminalInconsistencyDoesNotHangForever(unittest.TestCase):
    """A closed producer whose view never becomes consistent must not
    leave the protocol polling for the rest of time."""

    def _pollUntilRaises(self, harness, inputSet, limit=200):
        for poll in range(limit):
            try:
                harness.poll(inputSet)
            except RuntimeError as error:
                return poll + 1, str(error)

        return None, None

    def testAPermanentlyInconsistentViewEventuallyFails(self):
        polls, message = self._pollUntilRaises(_TerminalStallHarness(),
                                               _StuckClosedSet())

        self.assertIsNotNone(
            polls,
            "The producer closed declaring 100 items and only 99 are ever "
            "visible: polling for that hundredth row never ends.",
        )
        self.assertIn('99', message)
        self.assertIn('100', message)

    def testItGivesTheViewSeveralChancesFirst(self):
        """A lagging view usually catches up; do not fail on poll one."""
        polls, _ = self._pollUntilRaises(_TerminalStallHarness(),
                                         _StuckClosedSet())

        self.assertGreater(
            polls,
            3,
            "Giving up almost immediately would turn an ordinary lag into "
            "a failed protocol.",
        )

    def testProgressResetsTheCount(self):
        harness = _TerminalStallHarness()
        inputSet = _StuckClosedSet()

        for _ in range(5):
            harness.poll(inputSet)

        inputSet._visibleIds.append(100)
        harness.poll(inputSet)

        self.assertEqual(
            harness.__dict__.get('_terminalStallCounts', {}).get(
                '_lastInputId', 0),
            0,
            "The view did become consistent; nothing is stalled.",
        )

    def testWorkInFlightIsAlsoProgress(self):
        """A long scientific round must not be mistaken for a stall."""
        polls, _ = self._pollUntilRaises(
            _TerminalStallHarness(activeWork=True), _StuckClosedSet(),
            limit=60)

        self.assertIsNone(
            polls,
            "Work was in flight the whole time: that is progress, however "
            "long it takes.",
        )

    def testAConsistentViewIsNeverAffected(self):
        harness = _TerminalStallHarness()
        inputSet = _StuckClosedSet(declaredSize=99)

        for _ in range(50):
            _, consistent = harness.poll(inputSet)

        self.assertTrue(consistent)
