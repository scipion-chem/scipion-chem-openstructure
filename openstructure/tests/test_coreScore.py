# **************************************************************************
# *
# * Authors:   Joaquin Algorta (joaquin.algorta@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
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
import unittest

from pyworkflow.tests import BaseTest, setupTestProject, DataSet
from pwem.protocols import ProtImportPdb
from pwchem.protocols import ProtChemImportSmallMolecules

from ..protocols import ProtCoreScore
from ..protocols.protocol_core_score import CORE_NOTE_ATTR, CORE_PB_ATTR, CORE_SCORE_ATTR
# The plugin's own copy is truncated and swallows failed assertions
from pwchem.utils import assertHandle

try:
    from biofold.protocols import ProtBoltzCofolding
except ImportError:
    ProtBoltzCofolding = None

POSES = 5


class TestCoreScore(BaseTest):
    """CORE Score of a Boltz-2 cofolding output.

    Cofolding is the only way to get an ensemble of poses of the same ligand, so the test
    predicts one first: it needs scipion-chem-biofold and a GPU.
    """
    @classmethod
    def setUpClass(cls):
        cls.ds = DataSet.getDataSet('model_building_tutorial')
        cls.dsLig = DataSet.getDataSet('smallMolecules')
        setupTestProject(cls)

    def _runCofolding(self):
        protPdb = self.newProtocol(ProtImportPdb, inputPdbData=1,
                                   pdbFile=self.ds.getFile('PDBx_mmCIF/1ake_start.pdb'))
        self.launchProtocol(protPdb)

        protMols = self.newProtocol(ProtChemImportSmallMolecules,
                                    filesPath=self.dsLig.getFile('sdf'), filesPattern='200[01].sdf')
        self.launchProtocol(protMols)

        protCofold = self.newProtocol(ProtBoltzCofolding,
                                      inputAtomStruct=protPdb.outputPdb,
                                      inputSmallMolecules=protMols.outputSmallMolecules,
                                      diffusionSamples=POSES, recyclingSteps=1, samplingSteps=50,
                                      maxParallelSamples=1, maxMsaSeqs=512, diffusionSamplesAff=2,
                                      samplingStepsAff=50, infPot=False)
        self.launchProtocol(protCofold)
        out = getattr(protCofold, 'outputSmallMolecules', None)
        assertHandle(self.assertIsNotNone, out, cwd=protCofold.getWorkingDir())
        return protCofold

    def _runCoreScore(self, protCofold):
        protCore = self.newProtocol(ProtCoreScore,
                                    inputSmallMolecules=protCofold.outputSmallMolecules,
                                    numberOfThreads=4)
        self.launchProtocol(protCore)
        return protCore

    @unittest.skipIf(ProtBoltzCofolding is None, 'scipion-chem-biofold is not installed')
    def test(self):
        protCofold = self._runCofolding()
        protCore = self._runCoreScore(protCofold)

        outSet = getattr(protCore, 'outputSmallMolecules', None)
        assertHandle(self.assertIsNotNone, outSet, cwd=protCore.getWorkingDir())
        self.assertEqual(outSet.getSize(), protCofold.outputSmallMolecules.getSize())
        self.assertTrue(outSet.isDocked())

        scores = {}
        for mol in outSet:
            self.assertTrue(hasattr(mol, CORE_SCORE_ATTR))
            self.assertTrue(hasattr(mol, CORE_PB_ATTR))
            self.assertTrue(hasattr(mol, CORE_NOTE_ATTR))
            score = getattr(mol, CORE_SCORE_ATTR).get()
            if score is not None:
                self.assertTrue(0 <= score <= 1, f'CORE Score out of range: {score}')
                # One score per ligand: every pose of a ligand carries the same value
                scores.setdefault(mol.getMolName(), set()).add(round(score, 6))

        self.assertTrue(scores, 'No ligand was scored')
        for molName, values in scores.items():
            self.assertEqual(len(values), 1, f'{molName} has several CORE Scores: {values}')