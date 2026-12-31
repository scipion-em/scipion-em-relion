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

import json
import threading
from collections import OrderedDict

import pyworkflow.protocol.constants as cons
import os


# Output names are claimed from several worker threads at once.
_outputNamesLock = threading.Lock()

# Per-item steps return one file per item here as their result files. On
# Continue, pyworkflow keeps a finished step finished only while its result
# files exist, so removing the ones of failed items makes their steps run
# again.
STEP_RESULTS_DIR = 'STEP_RESULTS'


class _StepArgScan:
    """Incremental scan state for one ``_collectStepArgKeys`` query.

    Steps are only ever appended to the step lists, and a FINISHED step
    never goes back, so a scan can resume where the previous one stopped
    instead of re-parsing the whole graph on every poll.
    """

    def __init__(self):
        self.keys = set()
        self.cursors = {}
        # Positions, not step objects: the step lists can be rebuilt, and a
        # held-on-to object would keep reporting the status it had back then.
        self.pending = set()


class RelionStreamingBase:
    """Shared streaming helpers for Relion SPA protocols.

    The persisted protocol step graph is the completion authority for every
    streaming protocol here (no DONE marker files), so the logic that reads
    it lives in one place instead of being repeated per protocol.

    Everything here is built to cost O(new items) per poll rather than
    O(items seen so far): a streaming protocol can accumulate millions of
    items, and a full rescan on every poll would make it slower the longer
    it runs.
    """

    # --------------------------- termination ---------------------------

    def _streamingMustStop(self):
        """True when a streaming loop has to give up polling.

        A failed step makes pyworkflow mark the protocol as FAILED and
        the executor break out of its own loop - and then join every
        running thread. A loop that keeps polling is never joined, so the
        run hangs with nothing left to do. The same applies once it has
        been aborted.
        """
        status = getattr(self, 'status', None)
        value = status.get() if hasattr(status, 'get') else status

        return value in (cons.STATUS_FAILED, cons.STATUS_ABORTED)

    # ------------------------ per-item artefacts -----------------------

    def _stepResultFiles(self, itemIds):
        """Result files for a per-item step, one per item it handled.

        Returned by the step, whatever became of its items: a failed item
        has its file removed when the next run starts, see
        _forgetStepResults.
        """
        resultsDir = self._getExtraPath(STEP_RESULTS_DIR)
        os.makedirs(resultsDir, exist_ok=True)
        paths = []

        for itemId in itemIds:
            path = os.path.join(resultsDir, '%06d.TXT' % itemId)
            open(path, 'a').close()
            paths.append(path)

        return paths

    def _forgetStepResults(self, itemIds):
        """Have the steps of these items run again on Continue.

        Called before pyworkflow compares the steps with the ones of the
        previous run, that is, from _insertAllSteps.
        """
        for itemId in itemIds:
            path = self._getExtraPath(STEP_RESULTS_DIR, '%06d.TXT' % itemId)

            if os.path.exists(path):
                os.remove(path)

    # -------------------------- failed items ---------------------------
    def _readIdList(self, fileName):
        """Ids written one per line in a file of extra/."""
        path = self._getExtraPath(fileName)

        if not os.path.exists(path):
            return set()

        with open(path) as handle:
            return {int(line) for line in handle if line.strip()}

    @staticmethod
    def _addFailedSummary(summary, failedIds, inputSet, itemsName):
        """Say in the summary that some items are not in the output: the
        run finishes anyway, so nothing else would tell the user."""
        if failedIds and inputSet is not None:
            summary.append("*WARNING:* %d of %d %s failed and are not in the "
                           "output, see the log. Use *Continue* to try them "
                           "again." % (len(failedIds), inputSet.getSize(),
                                       itemsName))

    def _itemScopedName(self, item, baseName):
        """A per-item artefact name two items can never share.

        A Set can hold two movies whose files differ only in their
        directory. Named after the basename alone they collide: one
        output overwrites the other, and both end up pointing at the
        survivor. The id keeps them apart and the original basename stays
        in the name so logs remain readable.
        """
        return '%06d__%s' % (item.getObjId(), baseName)

    def _itemScopedPath(self, item, baseName, pathFunc=None):
        """Path for a per-item artefact, scoped by the item's own id.

        Projects written before this was scoped hold the unscoped name,
        and those files are the user's results: when only the old one is
        on disk it is still the one returned, so Continue keeps working.
        """
        pathFunc = pathFunc or self._getExtraPath
        scoped = pathFunc(self._itemScopedName(item, baseName))

        if not os.path.exists(scoped):
            legacy = pathFunc(baseName)

            if os.path.exists(legacy):
                return legacy

        return scoped

    def _outputFileName(self, item, baseName, outputSet, pathFunc=None):
        """Path of a published file: the input's own name when it is free.

        Other protocols find an item's files by name (coordinates matched to
        a micrograph, a motion-corrected micrograph named after its movie),
        so outputs keep the input's file name. Only a second item with the
        same name, from another folder, gets its id in front instead of
        overwriting the first one's file.
        """
        pathFunc = pathFunc or self._getExtraPath
        scoped = pathFunc(self._itemScopedName(item, baseName))

        if os.path.exists(scoped):
            # Written with its id before: by a run made while every output
            # carried it, or because its name was already taken.
            return scoped

        with _outputNamesLock:
            owners = self.__dict__.setdefault('_outputNameOwners', {})
            owner = owners.get(baseName)

            if owner == item.getObjId() or (
                    owner is None
                    and baseName not in self._publishedFileNames(outputSet)):
                owners[baseName] = item.getObjId()
                return pathFunc(baseName)

        return scoped

    def _publishedFileNames(self, outputSet):
        """File names the items published so far use (read once per run).

        On a Continue, an item still to be written must not take the name
        of one already published: that file is the other one's.
        """
        names = getattr(self, '_publishedFileNamesCache', None)

        if names is None:
            fileNames = []

            if outputSet is not None:
                try:
                    fileNames = outputSet.getUniqueValues('_filename')
                except (NotImplementedError, TypeError, AttributeError):
                    fileNames = [item.getFileName() for item in outputSet]

            names = {os.path.basename(fn) for fn in fileNames or []}
            self._publishedFileNamesCache = names

        return names

    @staticmethod
    def _isEERMovie(movie):
        """Whether a movie is an EER file, the case some options depend on.

        Decided from the movie at hand, where the step runs: _validate runs
        in the process that launches the protocol, and flags it sets are
        gone in the one that executes the steps.
        """
        return (movie is not None and
                os.path.splitext(movie.getFileName())[1].lower() == '.eer')

    # ------------------------- input discovery -------------------------
    def _discoverIdsAfter(self, inputSet, lastId):
        """Discover logical ids above the current streaming watermark.

        The ``id > N`` filter is pushed down to the backend so an input Set
        that already holds millions of rows is not walked again on every
        poll. Backends that cannot filter fall back to a full id listing,
        which still beats hydrating every item.
        """
        if RelionStreamingBase._isEmptySet(inputSet):
            return [], lastId

        try:
            ids = list(inputSet.getUniqueValues('id', where='id > %d' % lastId))
        except (NotImplementedError, TypeError):
            ids = [itemId for itemId in inputSet.getUniqueValues('id')
                   if itemId > lastId]

        ids = sorted(ids)

        if ids:
            lastId = max(ids)

        return ids, lastId

    # ------------------------- batch scheduling ------------------------
    def _insertKeepingBatchRemainder(self, inputMics, insertSteps):
        """Schedule new micrographs, keeping the ones a batch left out.

        pwem only schedules whole batches while the stream is open and
        forgets the rest, but discovery never offers a micrograph twice:
        they wait in a remainder map and go with the next batch instead.
        ``insertSteps`` is pwem's own ``_insertNewMicsSteps``.
        """
        remainder = self.__dict__.setdefault('_batchRemainder', OrderedDict())

        for mic in inputMics:
            micKey = mic.getMicName()

            if micKey not in self.micDict:
                remainder.setdefault(micKey, mic)

        if not remainder:
            return []

        deps = insertSteps(list(remainder.values()))

        for micKey in list(remainder):
            if micKey in self.micDict:
                remainder.pop(micKey)

        return deps

    def _hasBatchRemainder(self):
        return bool(getattr(self, '_batchRemainder', None))

    # How many polls a closed producer may keep showing exactly the same
    # incomplete view before the protocol gives up on it.
    TERMINAL_STALL_POLLS = 10

    def _hasActiveStreamingWork(self):
        """Whether something is still in flight for this protocol.

        Work in flight is progress, however long it takes, so it must
        never be counted towards a terminal stall. Each protocol answers
        from what it has scheduled and not yet published; one that does
        not know returns True, which keeps the stall detector out of its
        way - and leaves it waiting forever on a stream that never ends.
        """
        return True

    def _recordTerminalProgress(self, inputSet, knownIds, watermarkAttr,
                                terminalConsistent):
        """Refuse to poll forever for rows that are never coming.

        A producer can close declaring more items than the consumer can
        see, and usually the rest turn up a moment later. When they do
        not - the declared size, what is known, and the watermark all
        stay exactly as they were, poll after poll, with nothing in
        flight - the protocol would otherwise sit there RUNNING for the
        rest of time. Say what is missing and fail instead.
        """
        if terminalConsistent or self._hasActiveStreamingWork():
            self.__dict__.setdefault('_terminalStallSignatures', {}).pop(
                watermarkAttr, None)
            self.__dict__.setdefault('_terminalStallCounts', {}).pop(
                watermarkAttr, None)

            return

        # One count per input stream: a protocol polling two of them in
        # turn would otherwise reset the other's count on every poll.
        signatures = self.__dict__.setdefault('_terminalStallSignatures', {})
        counts = self.__dict__.setdefault('_terminalStallCounts', {})
        signature = (inputSet.getSize(), len(knownIds),
                     getattr(self, watermarkAttr, 0))

        if signature == signatures.get(watermarkAttr):
            counts[watermarkAttr] = counts.get(watermarkAttr, 0) + 1
        else:
            signatures[watermarkAttr] = signature
            counts[watermarkAttr] = 1

        if counts[watermarkAttr] >= self.TERMINAL_STALL_POLLS:
            raise RuntimeError(
                "The input stream closed declaring %d items but only %d "
                "are visible, and that has not changed in %d polls with "
                "nothing left to process. Refusing to wait for rows that "
                "are not coming."
                % (inputSet.getSize(), len(knownIds),
                   counts[watermarkAttr]))

    def _reconcileClosedStreamIds(self, inputSet, discoveredIds, knownIds,
                                  producerClosed, watermarkAttr):
        """Recover late-visible ids, but only once the producer is closed.

        A producer can declare itself closed while some of its rows are
        not visible yet. Rescanning every poll to cover that would defeat
        the watermark, so the full listing happens only in this terminal
        reconciliation, and only while the declared size still exceeds
        what has actually been seen.
        """
        discoveredIds = list(discoveredIds)

        if not producerClosed:
            return discoveredIds, True

        expectedSize = inputSet.getSize()
        knownIds = set(knownIds)
        visibleKnownIds = knownIds.union(discoveredIds)

        if len(visibleKnownIds) >= expectedSize:
            self._recordTerminalProgress(inputSet, visibleKnownIds,
                                         watermarkAttr, True)

            return discoveredIds, True

        reconciledIds = list(inputSet.getUniqueValues('id'))

        if reconciledIds:
            setattr(self, watermarkAttr,
                    max(getattr(self, watermarkAttr, 0), max(reconciledIds)))

        visibleIds = set(discoveredIds)
        visibleIds.update(reconciledIds)

        newIds = [itemId for itemId in sorted(visibleIds)
                  if itemId not in knownIds]

        reconciledKnownIds = knownIds.union(visibleIds)
        terminalConsistent = len(reconciledKnownIds) >= expectedSize

        self._recordTerminalProgress(inputSet, reconciledKnownIds,
                                     watermarkAttr, terminalConsistent)

        return newIds, terminalConsistent

    @staticmethod
    def _refreshLogicalSet(inputSet):
        """Reload the Set's own properties, once per poll."""
        loadAllProperties = getattr(inputSet, 'loadAllProperties', None)

        if callable(loadAllProperties):
            loadAllProperties()

    def _loadLogicalSetItemsByIds(self, inputSet, itemIds, batchSize=500,
                                  refresh=True):
        """Load only the items behind ``itemIds``, never the whole Set."""
        itemIds = sorted(set(itemIds))

        if not itemIds:
            return []

        if refresh:
            self._refreshLogicalSet(inputSet)

        def cloneItem(item):
            clone = getattr(item, 'clone', None)
            return clone() if callable(clone) else item

        iterItems = getattr(inputSet, 'iterItems', None)

        if callable(iterItems):
            items = []

            try:
                for offset in range(0, len(itemIds), batchSize):
                    batch = itemIds[offset:offset + batchSize]
                    where = 'id IN (%s)' % ','.join(str(i) for i in batch)

                    for item in iterItems(orderBy='id', direction='ASC',
                                          where=where):
                        items.append(cloneItem(item))

                return items
            except (NotImplementedError, TypeError):
                pass

        getItem = getattr(inputSet, 'getItem', None)

        if callable(getItem):
            items = []

            for itemId in itemIds:
                try:
                    item = getItem('id', itemId)
                except (UnboundLocalError, KeyError):
                    item = None

                if item is not None:
                    items.append(cloneItem(item))

            return items

        wantedIds = set(itemIds)

        return [cloneItem(item) for item in inputSet
                if item.getObjId() in wantedIds]

    def _resumeWatermarkWithGaps(self, inputSet, processedIds):
        """Where to restart discovery after a Continue, plus what it skips.

        Starting a resumed run at the highest already-processed id keeps the
        first poll from hydrating everything a previous run dealt with. On
        its own that would silently drop any lower id that was never
        processed - one that arrived late, or whose step failed - so the
        ids below the watermark are listed once (ids only, nothing
        hydrated) and the unprocessed ones are handed back as gaps.
        """
        processedIds = set(processedIds)

        if not processedIds or self._isEmptySet(inputSet):
            return 0, set()

        watermark = max(processedIds)

        try:
            seenIds = set(inputSet.getUniqueValues(
                'id', where='id <= %d' % watermark))
        except (NotImplementedError, TypeError):
            seenIds = {itemId for itemId in inputSet.getUniqueValues('id')
                       if itemId <= watermark}

        return watermark, seenIds - processedIds

    def _getKnownStreamIds(self, watermarkAttr):
        """Ids already seen on the stream tracked by ``watermarkAttr``.

        A protocol can watch several inputs at once - coordinates,
        micrographs, CTFs - and each advances on its own, so each gets its
        own watermark and its own set of seen ids.
        """
        allKnown = getattr(self, '_knownStreamIds', None)

        if allKnown is None:
            allKnown = {}
            self._knownStreamIds = allKnown

        return allKnown.setdefault(watermarkAttr, set())

    def _discoverNewInputItems(self, inputSet, watermarkAttr, knownIds):
        """Discover and load the items added since the last poll.

        Returns ``(items, producerClosed, terminalConsistent)``.
        """
        # Refresh the Set's own properties first: isStreamClosed() reads
        # one of them, and a stale value would keep the protocol polling
        # forever after the producer has actually closed. Once here is
        # enough for the whole poll.
        self._refreshLogicalSet(inputSet)

        lastId = getattr(self, watermarkAttr, 0)
        newIds, lastId = self._discoverIdsAfter(inputSet, lastId)
        setattr(self, watermarkAttr, lastId)

        producerClosed = inputSet.isStreamClosed()

        newIds, terminalConsistent = self._reconcileClosedStreamIds(
            inputSet, newIds, knownIds, producerClosed, watermarkAttr)

        items = self._loadLogicalSetItemsByIds(inputSet, newIds,
                                               refresh=False)

        return items, producerClosed, terminalConsistent

    # --------------------------- output state --------------------------
    @staticmethod
    def _isEmptySet(aSet):
        """Whether nothing has been added to a Set yet.

        The items of such a Set cannot be queried: its table is created
        with the first one. An output is like that while everything
        processed so far has failed or has given nothing.
        """
        getSize = getattr(aSet, 'getSize', None)

        return callable(getSize) and getSize() == 0

    @staticmethod
    def _getOutputIdSet(outputSet):
        """Published ids, as an id query instead of hydrating every item."""
        if outputSet is None or RelionStreamingBase._isEmptySet(outputSet):
            return set()

        getIdSet = getattr(outputSet, 'getIdSet', None)

        if callable(getIdSet):
            return set(getIdSet())

        return {item.getObjId() for item in outputSet}

    @staticmethod
    def _getOutputUniqueValues(outputSet, attribute):
        """One column of the output Set, without hydrating its items.

        Falls back to walking the Set only when the backend cannot answer
        the query, which keeps the fakes used by the tests working.
        """
        if outputSet is None or RelionStreamingBase._isEmptySet(outputSet):
            return None

        getUniqueValues = getattr(outputSet, 'getUniqueValues', None)

        if not callable(getUniqueValues):
            return None

        try:
            values = getUniqueValues(attribute)
        except (NotImplementedError, TypeError, KeyError, AttributeError):
            return None

        if values is None:
            return None

        if isinstance(values, dict):
            values = values.get(attribute)

            if values is None:
                return None

        return {value for value in values if value is not None}

    # ------------------------- step graph scans ------------------------
    def _iterKnownStreamingSteps(self):
        """Iterate the steps of this run and of the ones restored on resume.

        Steps restored from a previous execution live in ``_prevSteps``, so
        reading only ``_steps`` would make work that already finished before
        a Continue invisible and schedule it again.
        """
        seen = set()

        for attrName in ('_steps', '_prevSteps'):
            for step in getattr(self, attrName, None) or []:
                stepKey = id(step)

                if stepKey in seen:
                    continue

                seen.add(stepKey)
                yield step

    def _iterUnscannedSteps(self, scan, includePrevious=True):
        """Yield the steps a previous scan has not consumed yet.

        Steps are appended, never reordered, so each list is walked from
        where the last scan left off. Steps that matched but had not
        finished are carried over explicitly, since those are the only
        already-seen ones whose answer can still change.
        """
        attrNames = ('_steps', '_prevSteps') if includePrevious else ('_steps',)

        for attrName in attrNames:
            steps = getattr(self, attrName, None) or []
            start = scan.cursors.get(attrName, 0)

            if start > len(steps):
                # The list was replaced by a shorter one: rescan it.
                start = 0

            for index in range(start, len(steps)):
                yield (attrName, index), steps[index]

            scan.cursors[attrName] = len(steps)

        # Re-read the pending ones from the current lists, so a step that
        # has finished since is seen as finished now.
        for stepKey in list(scan.pending):
            attrName, index = stepKey
            steps = getattr(self, attrName, None) or []

            if index >= len(steps):
                scan.pending.discard(stepKey)
                continue

            yield stepKey, steps[index]

    @staticmethod
    def _getStepFuncName(step):
        funcName = getattr(step, 'funcName', None)

        if hasattr(funcName, 'get'):
            funcName = funcName.get()

        return funcName

    @staticmethod
    def _parseStepArgKeys(step, dictField, keyType):
        """Read the per-item keys a single persisted step carries.

        ``args[0]`` is either the key itself, a list of keys (batch step
        variant), or a serialized object - all three shapes are handled.
        """
        argsStr = getattr(step, 'argsStr', None)

        if hasattr(argsStr, 'get'):
            argsStr = argsStr.get('[]')

        try:
            args = json.loads(argsStr or '[]')
        except (TypeError, ValueError):
            return set()

        if not args:
            return set()

        value = args[0]

        if dictField is not None:
            if isinstance(value, dict):
                itemKey = value.get(dictField)

                if itemKey is not None:
                    return {itemKey}

            return set()

        candidates = value if isinstance(value, list) else [value]

        return {candidate for candidate in candidates
                if keyType is None or isinstance(candidate, keyType)}

    def _getStepArgScan(self, funcNames, onlyFinished, dictField, keyType,
                        includePrevious=True):
        scans = getattr(self, '_streamingStepScans', None)

        if scans is None:
            scans = {}
            self._streamingStepScans = scans

        scanKey = (tuple(sorted(funcNames)), bool(onlyFinished), dictField,
                   keyType, bool(includePrevious))

        scan = scans.get(scanKey)

        if scan is None:
            scan = _StepArgScan()
            scans[scanKey] = scan

        return scan

    def _collectStepArgKeys(self, funcNames, onlyFinished=True,
                            dictField=None, keyType=None,
                            includePrevious=True):
        """Collect the per-item keys carried by matching persisted steps.

        :param funcNames: step function names to match.
        :param onlyFinished: when True, only steps already FINISHED count;
            when False, every step that has run or will still run counts
            (i.e. "scheduled"). A step restored from an earlier run counts
            only once FINISHED: pyworkflow never runs those again, so an
            interrupted or failed one must be scheduled anew - otherwise
            its item waits forever for it, or is dropped.
        :param dictField: set it when the step serializes the item as a dict
            (``args[0][dictField]`` holds the key) instead of carrying the
            key directly.
        :param keyType: optional type filter for the collected keys.
        :param includePrevious: when False, only steps of this run count,
            not the ones restored from an earlier run.

        The scan is incremental: the step graph grows with the stream, so
        re-parsing every step on every poll would cost O(steps processed
        so far) and get slower the longer the protocol runs.
        """
        scan = self._getStepArgScan(funcNames, onlyFinished, dictField,
                                    keyType, includePrevious)

        for stepKey, step in self._iterUnscannedSteps(scan, includePrevious):
            if self._getStepFuncName(step) not in funcNames:
                scan.pending.discard(stepKey)
                continue

            if stepKey[0] == '_prevSteps' and not step.isFinished():
                # Restored from an earlier run: it will never run again.
                scan.pending.discard(stepKey)
                continue

            if onlyFinished and not step.isFinished():
                # Keep looking at it: it can still finish later.
                scan.pending.add(stepKey)
                continue

            scan.pending.discard(stepKey)
            scan.keys.update(self._parseStepArgKeys(step, dictField, keyType))

        return set(scan.keys)
