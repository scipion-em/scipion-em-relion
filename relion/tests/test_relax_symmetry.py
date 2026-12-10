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

""" Relaxing the symmetry when continuing a run.

RELION does not store the symmetry being relaxed, so it has to be passed
again. These tests check the arguments, they do not run RELION.
"""

from pyworkflow.tests import BaseTest, setupTestOutput

from ..protocols import ProtRelionClassify3D, ProtRelionRefine3D


class TestRelionRelaxSymmetry(BaseTest):
    @classmethod
    def setUpClass(cls):
        setupTestOutput(cls)

    def _relaxed(self, prot):
        """ The symmetry that is passed to RELION. """
        args = {}
        prot._setSamplingArgs(args)

        return args.get('--relax_sym', None)

    def _continue(self, prot, **kwargs):
        newProt = type(prot)(doContinue=True, **kwargs)
        newProt.continueRun.set(prot)

        return newProt

    def _classify(self, **kwargs):
        args = dict(localAngularSearch=True, relaxSymm='C2')
        args.update(kwargs)

        return ProtRelionClassify3D(**args)

    def test_newRun(self):
        self.assertEqual('C2', self._relaxed(self._classify()))
        self.assertIsNone(self._relaxed(self._classify(relaxSymm='')))
        # the param is not visible
        self.assertIsNone(self._relaxed(
            self._classify(localAngularSearch=False)))
        self.assertIsNone(self._relaxed(
            self._classify(doImageAlignment=False)))
        self.assertEqual('C3', self._relaxed(
            ProtRelionRefine3D(relaxSymm='C3')))

    def test_continueTakesItFromThePreviousRun(self):
        """ Local searches do not matter, RELION does store those. """
        for local in [True, False]:
            self.assertEqual('C2', self._relaxed(self._continue(
                self._classify(), localAngularSearch=local)))

        self.assertEqual('C3', self._relaxed(self._continue(
            ProtRelionRefine3D(relaxSymm='C3'))))

    def test_continueTwice(self):
        # no alignment in the run in the middle
        second = self._continue(self._classify(), doImageAlignment=False)
        self.assertIsNone(self._relaxed(second))
        self.assertEqual('C2', self._relaxed(self._continue(second)))

    def test_continueWithAnother(self):
        self.assertEqual('C4', self._relaxed(
            self._continue(self._classify(), relaxSymm='C4')))

    def test_continueWithout(self):
        second = self._continue(self._classify(), relaxSymm='C1')
        self.assertIsNone(self._relaxed(second))
        self.assertIsNone(self._relaxed(self._continue(
            self._classify(relaxSymm=''))))
        # the param of the previous run was not visible, so it was not used
        self.assertIsNone(self._relaxed(self._continue(
            self._classify(localAngularSearch=False))))

    def test_stopRelaxingLasts(self):
        second = self._continue(self._classify(), relaxSymm='C1')
        self.assertIsNone(self._relaxed(self._continue(second)))
