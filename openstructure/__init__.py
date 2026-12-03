# **************************************************************************
# *
# * Authors:     Blanca Pueche (blanca.pueche@cnb.csic.es)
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
from scipion.install.funcs import InstallHelper

from pwchem import Plugin as pwchemPlugin

from .constants import CORE_SCORE_DIC, OPENSTRUCT_DIC

_version_ = '2.11'
_logo = "logo.png"
_references = ['']




class Plugin(pwchemPlugin):
    _homeVar = OPENSTRUCT_DIC['home']
    _pathVars = [OPENSTRUCT_DIC['home']]
    _supportedVersions = [OPENSTRUCT_DIC['version']]

    @classmethod
    def _defineVariables(cls):
        """ Return and write a variable in the config file.
        """
        cls._defineEmVar(OPENSTRUCT_DIC['home'], OPENSTRUCT_DIC['name'] + '-' + OPENSTRUCT_DIC['version'])

    @classmethod
    def defineBinaries(cls, env, default=True):

        installer = InstallHelper(
            OPENSTRUCT_DIC['name'],
            packageHome=cls.getVar(OPENSTRUCT_DIC['home']),
            packageVersion=OPENSTRUCT_DIC['version']
        )

        installer.getCondaEnvCommand(
            OPENSTRUCT_DIC['name'],
            binaryVersion=OPENSTRUCT_DIC['version'],
            pythonVersion='3.11'
        ).addCommand(
            f"{cls.getEnvActivationCommand(OPENSTRUCT_DIC)} && "
            "conda install -y -c conda-forge -c bioconda openstructure",
            "OPENSTRUCTURE_INSTALLED"
        ).addCommand(
            # core-score runs OST's ligand comparison, so it belongs in the same env
            f"{cls.getEnvActivationCommand(OPENSTRUCT_DIC)} && "
            f"pip install {CORE_SCORE_DIC['name']}=={CORE_SCORE_DIC['version']}",
            "CORE_SCORE_INSTALLED"
        ).addPackage(
            env,
            dependencies=['git', 'conda'],
            default=default
        )
