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
"""CORE Score of each cofolded ligand: how much its predicted poses agree."""
import csv
import json
import os
import shutil
import string

from Bio.PDB import MMCIFIO
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue

import pyworkflow.object as pwobj
import pyworkflow.protocol.params as params
from pwem.protocols import EMProtocol

from pwchem.objects import SetOfSmallMolecules
from pwchem.utils import parseAtomStruct

from openstructure import Plugin
from openstructure.constants import CORE_NEIGHBOURS, CORE_SCORE_DIC, OPENSTRUCT_DIC

MIN_POSES = CORE_NEIGHBOURS + 1

CORE_SCORE_ATTR = '_coreScore'
CORE_PB_ATTR = '_corePBValid'
CORE_NOTE_ATTR = '_coreNote'

#: core-score starts one process per worker, and each of those is kept to one thread. Its own
#: process (RDKit, numpy, PoseBusters) is not, and its OpenMP/BLAS pools spin up one thread per
#: core for no gain in speed, so the number of workers is the only thing that sets the cores used
SINGLE_THREAD_ENV = 'OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1'

LIGAND_RESNAME = 'LIG'


def freeChainId(model):
    """A chain id the receptor does not use, for the ligand"""
    used = {chain.id for chain in model}
    free = [c for c in string.ascii_uppercase + string.ascii_lowercase + string.digits
            if c not in used]
    if not free:
        raise ValueError('The receptor already uses every chain id, so the ligand cannot be added')
    return free[0]


def readPoseAtoms(poseFile):
    """[(element, (x, y, z))] of the pose's heavy atoms, from its V2000 SDF.

    The poses of a cofolding protocol are written as SDF, and only the coordinates and
    the elements are needed here, so the file is read directly rather than through RDKit
    (which lives in its own conda environment, not in Scipion's).
    """
    with open(poseFile) as f:
        lines = f.read().splitlines()
    if len(lines) < 4:
        raise ValueError(f'{poseFile} is not a readable SDF file')
    counts = lines[3]
    if 'V2000' not in counts:
        raise ValueError(f'{poseFile} is not a V2000 SDF file ({counts.strip()}); the pose files '
                        f'of a cofolding protocol are')
    try:
        nAtoms = int(counts[:3])
    except ValueError:
        raise ValueError(f'{poseFile} has an unreadable SDF counts line: {counts.strip()}')

    atoms = []
    for line in lines[4:4 + nAtoms]:
        element = line[31:34].strip().capitalize()
        if element in ('H', 'D'):
            continue
        atoms.append((element, (float(line[:10]), float(line[10:20]), float(line[20:30]))))
    if len(atoms) < 1:
        raise ValueError(f'{poseFile} holds no heavy atom')
    return atoms


def writeComplex(receptorFile, poseFile, outFile):
    """Receptor + ligand as mmCIF, which is what core-score reads. Returns the ligand chain.

    The ligand goes in a chain of its own as a non-polymer HETATM residue, so core-score
    can tell it apart from the receptor.
    """
    structure = parseAtomStruct(receptorFile)
    if structure is None:
        raise ValueError(f'Unreadable receptor {receptorFile}: a PDB or mmCIF file is needed')
    for extra in list(structure)[1:]:
        structure.detach_child(extra.id)
    model = structure[0]
    for chain in model:
        for residue in chain:
            for atom in [a for a in residue if a.element == 'H']:
                residue.detach_child(atom.get_id())

    ligChain = freeChainId(model)
    chain = Chain(ligChain)
    residue = Residue((f'H_{LIGAND_RESNAME}', 1, ' '), LIGAND_RESNAME, '')
    counts = {}
    for element, position in readPoseAtoms(poseFile):
        counts[element] = counts.get(element, 0) + 1
        name = f'{element.upper()}{counts[element]}'
        # Biopython checks the element against its own table, which is upper case
        residue.add(Atom(name, position, 0.0, 1.0, ' ', name, None, element=element.upper()))
    chain.add(residue)
    model.add(chain)

    io = MMCIFIO()
    io.set_structure(structure)
    io.save(str(outFile))
    return ligChain


class ProtCoreScore(EMProtocol):
    """
    AI generated:
    
    Score how much the predicted poses of each ligand agree with each other, with
    CORE Score.

    Cofolding models (Boltz-2, Chai-1, Protenix, IntelliFold, OpenFold3, AlphaFold 3)
    sample several poses per ligand. When those samples converge on one binding mode the
    prediction is usually right, and when they scatter it usually is not: that agreement
    predicts correctness better than the models' own confidence scores do.

    How it is computed
    ------------------
    Every pose of a ligand is compared with every other with OpenStructure
    (symmetry-corrected ligand RMSD after superposing the binding sites). Each pose's
    RMSDs to its %(neighbours)d closest neighbours are capped at the threshold and divided by it,
    and their mean is that pose's penalty. CORE is one minus the mean penalty, so:

    - *1*: every pose reproduces every other one exactly.
    - *0*: no pose has a neighbour within the threshold.

    Reading it
    ----------
    The score belongs to the ligand, not to the pose: every pose of a ligand carries the
    same value. In the paper's benchmark, 96%% of the top-scoring tenth of ensembles had a
    correct top pose, against about 6%% of the bottom tenth. There is no calibrated cutoff,
    so compare the ligands of your own run with each other rather than against a fixed
    number.

    It says whether to trust the prediction for a ligand, *not* which of its poses is the
    best one. A low score also means the right pose may not be in the set at all, so
    re-ranking will not rescue it. A flexible ligand with genuinely several binding modes
    also scores low.

    Output columns
    --------------
    - *%(score)s*: the ligand's CORE Score (0-1), the same on each of its poses.
    - *%(valid)s*: whether the pose passes every PoseBusters "dock" check, when they ran.
    - *%(note)s*: why a ligand has no score, when it has none.

    Every pose counts towards its ligand's score, whatever its PoseBusters verdict: the
    check is reported, never acted on. To leave the physically impossible poses out, run
    the PoseBusters protocol on the set first and score what it keeps.

    Warnings
    --------
    CORE needs at least %(minPoses)d poses per ligand, and was validated on 25. With only a
    handful of poses the score is coarse: sample more (more diffusion samples, or
    several seeds) before trusting it.

    It was validated on cofolding ensembles, not on docking poses, whose diversity is
    driven by the search settings rather than by the model's own uncertainty.

    Reference: Broster, Popovic, Kondinskaia, Deane & Imrie, arXiv:2611.27058 (2026)
    """
    _label = 'core score'

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection(label='Input')
        group = form.addGroup('Input')
        group.addParam('inputSmallMolecules', params.PointerParam, pointerClass='SetOfSmallMolecules',
                       label='Input docked molecules: ',
                       help='Docked poses to score, normally the output of a cofolding protocol. '
                            'The poses of each ligand form one ensemble, and each ensemble gets '
                            'one score.')
        group.addParam('poolBackends', params.BooleanParam, default=False,
                       label='Pool poses of different runs: ',
                       help='Off (default): poses of the same ligand predicted by different runs '
                            'form one ensemble each, so each run is scored on its own.\n\n'
                            'On: they are pooled into one ensemble per ligand. That measures '
                            'whether different models agree with each other, which is not what '
                            'CORE Score was validated on.')
        group = form.addGroup('Parameters')
        group.addParam('threshold', params.FloatParam, default=2.0,
                       label='RMSD threshold (A): ',
                       help='Pairs further apart than this count as complete disagreement. 2 A is '
                            'the value used in the paper, and matches the usual cutoff for a '
                            'correct pose. A smaller value (e.g. 1 A) asks the poses to agree '
                            'more closely.')
        group.addParam('runPoseBusters', params.BooleanParam, default=True,
                       label='Run PoseBusters checks: ',
                       help=f'Have core-score run PoseBusters\' "dock" checks (bond lengths and '
                            f'angles, internal clashes, internal energy, overlap with the protein) '
                            f'on every pose and report the verdict as {CORE_PB_ATTR}.\n\n'
                            f'It does not change the score: core-score uses every pose whatever '
                            f'its verdict. Use pwchem\'s PoseBusters protocol to actually filter '
                            f'a set.')
        group.addParam('timeout', params.IntParam, default=0, expertLevel=params.LEVEL_ADVANCED,
                       label='Timeout per comparison (s): ',
                       help='Seconds a single pose-against-pose comparison may take before it is '
                            'killed; 0 means no limit. A very symmetric ligand can make '
                            'OpenStructure try a huge number of atom matchings. A comparison that '
                            'times out leaves its whole ligand without a score.')

        form.addParallelSection(threads=4, mpi=0)

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareStep)
        self._insertFunctionStep(self.coreScoreStep)
        self._insertFunctionStep(self.createOutputStep)

    def prepareStep(self):
        """One complex (receptor + ligand) per pose, for core-score to compare"""
        complexDir = os.path.join(self.getWorkDir(), 'complexes')
        os.makedirs(complexDir, exist_ok=True)

        prepared = []
        for n, pose in enumerate(self.getPoses(), start=1):
            complexFile = os.path.join(complexDir, f'{n}.cif')
            ligChain = writeComplex(pose['receptorFile'], pose['poseFile'], complexFile)
            prepared.append(dict(pose, complexFile=complexFile, ligandChain=ligChain))

        with open(os.path.join(self.getWorkDir(), 'prepared.json'), 'w') as f:
            json.dump(prepared, f, indent=1)

    def coreScoreStep(self):
        self.writeInputCsv()
        # core-score refuses a non-empty output directory, which a re-run would have
        shutil.rmtree(self.getResultsDir(), ignore_errors=True)

        args = f'{self.getInputCsv()} --out {self.getResultsDir()} ' \
               f'--rmsd-thresholds {self.threshold.get()} --workers {self.numberOfThreads.get()}'
        if not self.runPoseBusters.get():
            args += ' --skip-posebusters'
        if self.timeout.get():
            args += f' --timeout {self.timeout.get()}'
        # core-score exits 1 when some ensemble could not be scored, having written the rest
        args += f' || test -f {os.path.join(self.getResultsDir(), "core_scores.csv")}'

        Plugin.runCondaCommand(self, args=args, condaDic=OPENSTRUCT_DIC,
                               program=f'{SINGLE_THREAD_ENV} core-score')

    def writeInputCsv(self):
        """core-score's input: every pose, grouped by ligand"""
        ensembles = {}
        for pose in self.getPreparedPoses():
            ensembles.setdefault(pose['ensemble'], []).append(pose)

        rows = []
        for name, poses in ensembles.items():
            if len(poses) < MIN_POSES:
                self.info(f'{name}: {len(poses)} pose(s), CORE needs at least {MIN_POSES}; skipped')
                continue
            # core-score takes the ligand itself too, to find it inside each complex
            rows += [{'ensemble': name, 'ligand': poses[0]['poseFile'], 'predictions': pose['complexFile'],
                      'ligand_chain': pose['ligandChain']} for pose in poses]
        if not rows:
            raise ValueError(f'No ligand has {MIN_POSES} poses, so none can be scored. Predict '
                            f'more poses per ligand (more diffusion samples, or several seeds).')

        with open(self.getInputCsv(), 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=['ensemble', 'ligand', 'predictions', 'ligand_chain'])
            writer.writeheader()
            writer.writerows(rows)

    def createOutputStep(self):
        scores = self.parseScores()
        pbValid = self.parsePoseBusters()
        inputSet = self.inputSmallMolecules.get()

        outputSet = SetOfSmallMolecules().create(outputPath=self._getPath())
        outputSet.copyInfo(inputSet)
        scored = 0
        for mol in inputSet:
            newMol = mol.clone()
            score, note = scores.get(self.getEnsembleName(mol),
                                     (None, f'Fewer than {MIN_POSES} poses'))
            setattr(newMol, CORE_SCORE_ATTR, pwobj.Float(score))
            if self.runPoseBusters.get():
                setattr(newMol, CORE_PB_ATTR,
                        pwobj.Boolean(pbValid.get(os.path.abspath(mol.getPoseFile()))))
            setattr(newMol, CORE_NOTE_ATTR, pwobj.String(note))
            outputSet.append(newMol)
            if score is not None:
                scored += 1

        if not scored:
            raise RuntimeError('No ligand could be scored. The notes of the output molecules, and '
                            f'{self.getResultsDir()}, say why.')
        outputSet.updateMolClass()
        self._defineOutputs(outputSmallMolecules=outputSet)
        self._defineSourceRelation(self.inputSmallMolecules, outputSet)

    # --------------------------- UTILS functions -----------------------------------
    def getWorkDir(self):
        return os.path.abspath(self._getExtraPath('coreScore'))

    def getResultsDir(self):
        return os.path.join(self.getWorkDir(), 'results')

    def getEnsembleName(self, mol):
        """Ensemble of a molecule: every pose of one ligand, of one docking run"""
        return mol.getUniqueName(pose=False, dock=not self.poolBackends.get())

    def getPoses(self):
        """Every pose of the input set: {ensemble, poseFile, receptorFile} each.

        Poses the cofolding protocol discarded are not here: they are not in its output
        set, and they were dropped for disagreeing with the ligand it was asked to fold.
        """
        return [{'ensemble': self.getEnsembleName(mol),
                 'poseFile': os.path.abspath(mol.getPoseFile()),
                 'receptorFile': os.path.abspath(mol.getProteinFile())}
                for mol in self.inputSmallMolecules.get()]

    def getPreparedPoses(self):
        """The complexes written in the prepare step"""
        with open(os.path.join(self.getWorkDir(), 'prepared.json')) as f:
            return json.load(f)

    def getInputCsv(self):
        return os.path.join(self.getWorkDir(), 'core_score_input.csv')

    def parsePoseBusters(self):
        """{pose file: PoseBusters verdict}, from the complex each pose was scored as"""
        predictions = os.path.join(self.getResultsDir(), 'predictions.csv')
        if not self.runPoseBusters.get() or not os.path.exists(predictions):
            return {}

        poseOf = {pose['complexFile']: pose['poseFile'] for pose in self.getPreparedPoses()}
        verdicts = {}
        with open(predictions) as f:
            for row in csv.DictReader(f):
                # core-score names each prediction relative to its input CSV
                complexFile = os.path.abspath(os.path.join(self.getWorkDir(), row['prediction']))
                poseFile = poseOf.get(complexFile)
                if poseFile and row.get('pb_valid'):
                    verdicts[os.path.abspath(poseFile)] = row['pb_valid'] == 'True'
        return verdicts

    def parseScores(self):
        """{ensemble: (CORE Score, note)}"""
        scores = {}
        with open(os.path.join(self.getResultsDir(), 'core_scores.csv')) as f:
            for row in csv.DictReader(f):
                value = row.get('core_score')
                scores[row['ensemble']] = (float(value) if value else None,
                                           row.get('note') or '')
        return scores

    # --------------------------- INFO functions -----------------------------------
    def _summary(self):
        summary = []
        scoresFile = os.path.join(self.getResultsDir(), 'core_scores.csv')
        if not os.path.exists(scoresFile):
            return ['Not scored yet']

        with open(scoresFile) as f:
            rows = list(csv.DictReader(f))
        scored = [(r['ensemble'], float(r['core_score'])) for r in rows if r.get('core_score')]
        summary.append(f'Scored {len(scored)} of {len(rows)} ligand ensemble(s), '
                       f'threshold {self.threshold.get()} A')
        if scored:
            summary.append(f'Mean CORE Score: {sum(s for _, s in scored) / len(scored):.3f}')
            best = max(scored, key=lambda s: s[1])
            worst = min(scored, key=lambda s: s[1])
            summary.append(f'Highest: {best[0]} ({best[1]:.3f}); lowest: {worst[0]} ({worst[1]:.3f})')
        if self.runPoseBusters.get():
            valid = sum(int(r.get('valid_prediction_count') or 0) for r in rows)
            poses = sum(int(r.get('prediction_count') or 0) for r in rows)
            summary.append(f'PoseBusters valid: {valid} of {poses} scored pose(s)')
        return summary

    def _methods(self):
        return ['CORE Score (agreement between the predicted poses of each ligand) computed with '
                'core-score %s, which compares every pair of poses with OpenStructure %s. '
                'Broster et al., arXiv:2611.27058 (2026).'
                % (CORE_SCORE_DIC['version'], OPENSTRUCT_DIC['version'])]

    def _validate(self):
        errors = []
        inputSet = self.inputSmallMolecules.get()
        if inputSet and not inputSet.isDocked():
            errors.append('The input molecules must be docked (or cofolded) poses.')
        if self.threshold.get() <= 0:
            errors.append('The RMSD threshold must be positive.')
        return errors

    def _warnings(self):
        warnings = []
        inputSet = self.inputSmallMolecules.get()
        if inputSet:
            counts = {}
            for mol in inputSet:
                name = self.getEnsembleName(mol)
                counts[name] = counts.get(name, 0) + 1
            few = [n for n, c in counts.items() if c < MIN_POSES]
            if few:
                warnings.append(f'{len(few)} ligand(s) have fewer than {MIN_POSES} poses and will '
                                f'not be scored: {", ".join(sorted(few)[:5])}'
                                f'{"..." if len(few) > 5 else ""}')
            small = [n for n, c in counts.items() if MIN_POSES <= c < 10]
            if small:
                warnings.append(f'{len(small)} ligand(s) have fewer than 10 poses. CORE Score was '
                                f'validated on 25 poses per ligand; with a handful it is a coarse '
                                f'measure.')
        return warnings


# The help is the class docstring, which Python only keeps as a plain literal: its values
# are filled in here, from the constants the protocol itself uses
ProtCoreScore.__doc__ = ProtCoreScore.__doc__ % {
    'neighbours': CORE_NEIGHBOURS, 'minPoses': MIN_POSES,
    'score': CORE_SCORE_ATTR, 'valid': CORE_PB_ATTR, 'note': CORE_NOTE_ATTR}
