#!/usr/bin/env python3

###############################################################################
#                                                                             #
# RMG - Reaction Mechanism Generator                                          #
#                                                                             #
# Copyright (c) 2002-2026 Prof. William H. Green (whgreen@mit.edu),           #
# Prof. Richard H. West (r.west@neu.edu) and the RMG Team (rmg_dev@mit.edu)   #
#                                                                             #
# Permission is hereby granted, free of charge, to any person obtaining a     #
# copy of this software and associated documentation files (the 'Software'),  #
# to deal in the Software without restriction, including without limitation   #
# the rights to use, copy, modify, merge, publish, distribute, sublicense,    #
# and/or sell copies of the Software, and to permit persons to whom the       #
# Software is furnished to do so, subject to the following conditions:        #
#                                                                             #
# The above copyright notice and this permission notice shall be included in  #
# all copies or substantial portions of the Software.                         #
#                                                                             #
# THE SOFTWARE IS PROVIDED 'AS IS', WITHOUT WARRANTY OF ANY KIND, EXPRESS OR  #
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,    #
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE #
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER      #
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING     #
# FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER         #
# DEALINGS IN THE SOFTWARE.                                                   #
#                                                                             #
###############################################################################

import os
import sys

from setuptools import setup

# On macOS, conda-forge Python bakes duplicate -Wl,-rpath flags into its sysconfig data,
# which causes every compiled extension to have duplicate LC_RPATH Mach-O load commands
# that macOS rejects on import.  Deduplicate the linker flags here, before Cython
# generates any .so files, so they are built clean.  This patches the live dict that
# setuptools reads during build_ext, keeping the conda env itself untouched.
if sys.platform == 'darwin':
    import sysconfig as _sysconfig
    _cv = _sysconfig.get_config_vars()
    for _k in ('LDFLAGS', 'LDSHARED', 'BLDSHARED', 'PY_LDFLAGS'):
        _v = _cv.get(_k) or ''
        if _v:
            _seen: set = set()
            _cv[_k] = ' '.join(x for x in _v.split() if not (x in _seen or _seen.add(x)))
            if _v != _cv[_k]:
                print(f"Deduplicated {_k} from '{_v}' to '{_cv[_k]}'")

try:
    from Cython.Build import cythonize
    from Cython.Compiler import Options
except ImportError:
    print('Cython (https://cython.org/) is required to build or install RMG Py.')
    raise
    
try:
    import numpy
except ImportError:
    print('NumPy (https://numpy.scipy.org/) is required to build or install RMG Py.')
    raise

from setuptools import find_packages

# Create annotated HTML files for each of the Cython modules
Options.annotate = False

directives = {
    # Set input language version to python 3
    'language_level': 3,
    # Turn on profiling capacity for all Cython modules
    # 'profile': True,
    # Embed call signatures in cythonized files - enable when building documentation
    # 'embedsignature': True,
}

# Number of extensions to cythonize and compile, at the same time.
# Set RMG_BUILD_JOBS to override.
if os.environ.get('RMG_BUILD_JOBS'):
    build_jobs = int(os.environ['RMG_BUILD_JOBS'])
else:
    try:
        cpus = len(os.sched_getaffinity(0))  # respects the limits set by e.g. Slurm
    except (AttributeError, OSError):  # not available on macOS, or system call failed
        cpus = os.cpu_count() or 1
    # The cap of 8 limits memory use (up to 400 MB per job).
    # More jobs would hardly help because a few big files dominate.
    build_jobs = min(cpus, 8)

ext_modules = [
    # RMG
    'rmgpy/rmgobject.pyx',
    # Kinetics
    'rmgpy/kinetics/arrhenius.pyx',
    'rmgpy/kinetics/chebyshev.pyx',
    'rmgpy/kinetics/kineticsdata.pyx',
    'rmgpy/kinetics/falloff.pyx',
    'rmgpy/kinetics/model.pyx',
    'rmgpy/kinetics/tunneling.pyx',
    'rmgpy/kinetics/surface.pyx',
    'rmgpy/kinetics/uncertainties.pyx',
    # Molecules and molecular representations
    'rmgpy/molecule/atomtype.py',
    'rmgpy/molecule/element.py',
    'rmgpy/molecule/graph.pyx',
    'rmgpy/molecule/group.py',
    'rmgpy/molecule/molecule.py',
    'rmgpy/molecule/symmetry.py',
    'rmgpy/molecule/vf2.pyx',
    'rmgpy/molecule/converter.py',
    'rmgpy/molecule/translator.py',
    'rmgpy/molecule/util.py',
    'rmgpy/molecule/inchi.py',
    'rmgpy/molecule/resonance.py',
    'rmgpy/molecule/pathfinder.py',
    'rmgpy/molecule/kekulize.pyx',
    # Pressure dependence
    'rmgpy/pdep/collision.pyx',
    'rmgpy/pdep/configuration.pyx',
    'rmgpy/pdep/me.pyx',
    'rmgpy/pdep/msc.pyx',
    'rmgpy/pdep/reaction.pyx',
    'rmgpy/pdep/rs.pyx',
    'rmgpy/pdep/cse.pyx',
    # Statistical mechanics
    'rmgpy/statmech/conformer.pyx',
    'rmgpy/statmech/mode.pyx',
    'rmgpy/statmech/rotation.pyx',
    'rmgpy/statmech/schrodinger.pyx',
    'rmgpy/statmech/torsion.pyx',
    'rmgpy/statmech/translation.pyx',
    'rmgpy/statmech/vibration.pyx',
    # Thermodynamics
    'rmgpy/thermo/thermodata.pyx',
    'rmgpy/thermo/model.pyx',
    'rmgpy/thermo/nasa.pyx',
    'rmgpy/thermo/wilhoit.pyx',
    # Miscellaneous
    'rmgpy/constants.py',
    'rmgpy/quantity.py',
    'rmgpy/reaction.py',
    'rmgpy/species.py',
    'rmgpy/chemkin.pyx',
    # solvers
    'rmgpy/solver/base.pyx',
    'rmgpy/solver/simple.pyx',
    'rmgpy/solver/liquid.pyx',
    'rmgpy/solver/mbSampled.pyx',
    'rmgpy/solver/surface.pyx',
]

# `make install` sets RMG_SKIP_EXT=1 for its `pip install -e` step, because it has already
# built the extensions in place. This just saves wasted time.
if os.environ.get('RMG_SKIP_EXT') == '1':
    print('RMG_SKIP_EXT=1: not building the Cython extensions.')
    ext_modules = []

scripts = [
    'rmg.py',
    'Arkane.py',
    'scripts/checkModels.py',
    'scripts/diffModels.py',
    'scripts/generateChemkinHTML.py',
    'scripts/generateFluxDiagram.py',
    'scripts/generateReactions.py',
    'scripts/machineWriteDatabase.py',
    'scripts/mergeModels.py',
    'scripts/rmg2to3.py',
    'scripts/simulate.py',
    'scripts/standardizeModelSpeciesNames.py',
    'scripts/thermoEstimator.py',
    'scripts/isotopes.py',
]

# Read the version number
exec(open('rmgpy/version.py').read())

# Initiate the build and/or installation.
# The guard is needed because cythonize's worker processes import this file again on macOS.
if __name__ == '__main__':
    setup(
        name='reactionmechanismgenerator',
        version=__version__,
        description='Reaction Mechanism Generator',
        author='William H. Green and the RMG Team',
        author_email='rmg_dev@mit.edu',
        url='https://reactionmechanismgenerator.github.io',
        python_requires='>=3.10,<3.12',
        packages=find_packages(where='.', include=["rmgpy*"]) + find_packages(where='.', include=["arkane*"]),
        scripts=scripts,
        entry_points={
            'console_scripts': [
                'rmg.py = rmgpy.__main__:main',
                'Arkane.py = arkane.__main__:main',
            ],
        },
        include_package_data=True,
        package_data={
            "": ["*.pxd"],
        },
        ext_modules=cythonize(ext_modules, compiler_directives=directives, nthreads=build_jobs),
        options={'build_ext': {'parallel': build_jobs}},  # `build_ext --parallel N` overrides this
        include_dirs=numpy.get_include(),
        install_requires=["Cython", "numpy"],
    )
