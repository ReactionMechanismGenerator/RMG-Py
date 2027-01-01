.. _anacondaDeveloper:

*******************************************************************************************
Installation by Source Using Anaconda Environment for Unix-based Systems: Linux and Mac OSX
*******************************************************************************************

These steps install RMG-Py from source on Linux or MacOS, in a conda environment of its own.
Steps 1 and 2 set up your computer, and only need doing once.

#. Install the system-level build tools, and check that they are up to date.

   A few dependencies should not be installed via conda:
   `Git <https://git-scm.com/>`_ for version control, `GNU Make <https://www.gnu.org/software/make/>`_, and C and C++ compilers.
   RMG-Py compiles Cython extensions during installation, so the compilers must be reasonably modern or the build will fail.

   **On MacOS**, these all come with Apple's Xcode Command Line Tools. To install them, run::

       xcode-select --install

   If they are already installed, check their version with::

       pkgutil --pkg-info=com.apple.pkg.CLTools_Executables

   The first part of the version number should be close to your MacOS version (shown by ``sw_vers``).
   If they are more than a year or two old, update them through Software Update in System Settings,
   or download the latest Command Line Tools from `Apple Developer Downloads <https://developer.apple.com/download/all/>`_ (free Apple ID required).

   **On Linux**, you can check whether ``git``, ``gcc``, ``g++`` and ``make`` are already installed by simply calling them via the command line, which
   will let you know if they are missing. To install any missing packages, use the package manager for your system.

   a. On Ubuntu and Debian the package manager is ``apt`` ::

       sudo apt install git gcc g++ make

   b. On Fedora and Red Hat derivatives (RHEL 8+) the package manager is ``dnf`` ::

       sudo dnf install git gcc gcc-c++ make

   c. For Red Hat 7 and lower, replace ``dnf`` with ``yum`` in the preceding.

   d. On openSUSE the package manager is ``zypper``::

       sudo zypper install git gcc gcc-c++ make

   e. On Manjaro or Arch Linux the package manager is ``pacman`` ::

       sudo pacman -S git gcc make

#. Install the ``conda`` package manager, or check that it is up to date.

   If you do not already have ``conda``, install it via ``miniforge``, by following the `Miniforge installation instructions <https://github.com/conda-forge/miniforge?tab=readme-ov-file#install>`_.
   Then close and reopen your terminal, so that it can find the ``conda`` command.

   If you already have ``conda``, check its version with ``conda -V``. We recommend 26.3 or later. To update::

       conda update -n base -c conda-forge conda

   If ``conda update`` does not advance the version (which can happen), install a specific release explicitly, e.g.::

       conda install -n base -c conda-forge conda=26.3

#. Install the latest versions of RMG and RMG-database through cloning the source code via Git. Make sure to start in an
   appropriate local directory where you want both RMG-Py and RMG-database folders to exist.
   Keep the two folders next to each other, because RMG-Py looks for the database in ``../RMG-database`` by default.
   Github has deprecated password authentication from the command line, so it
   is preferred to clone the repositories using ``ssh``::

    git clone git@github.com:ReactionMechanismGenerator/RMG-Py.git
    git clone git@github.com:ReactionMechanismGenerator/RMG-database.git

   It is still possible to clone the repositories using ``https`` if you are
   unfamiliar with ``ssh``::

    git clone https://github.com/ReactionMechanismGenerator/RMG-Py.git
    git clone https://github.com/ReactionMechanismGenerator/RMG-database.git

   For information on using ``ssh`` with GitHub see the `Connecting to GitHub with SSH <https://docs.github.com/en/authentication/connecting-to-github-with-ssh>`_

#. Navigate to the RMG-Py directory ::

    cd RMG-Py

#. Create the conda environment for RMG-Py.

   To create an environment called ``rmg_env`` containing all that you need for RMG, run::

    conda create --file environment.yml --name rmg_env

   You can give it a different name (such as ``rmg_env2``), but then use that name wherever these instructions say ``rmg_env``.

   If your version of conda is older than 26.3 (check with ``conda -V``), use this command instead::

    conda env create -f environment.yml -n rmg_env

   If you get an error that the ``conda`` command was not found
   (for example if you only just installed it)
   then close and reopen your terminal (or log out and log in again) to refresh your environment variables.

   NOTE: You may wish to forbid ``conda`` from installing from the Anaconda channels due to licensing restrictions.
   The ``environment.yml`` file already forbids using default channels, but you may further add the file ``.condarc`` to your RMG-Py directory (or modify the ``.condarc`` in your home directory) with the following contents before creating the environment: ::

     channels:
       - conda-forge
       - nodefaults
     channel_priority: strict
     custom_channels:
         main: null
         r: null
         anaconda: null
         msys2: null

#. Activate conda environment ::

    conda activate rmg_env

   You will need to do this in every new terminal in which you want to use RMG.

#. Compile and install RMG-Py, after activating the conda environment ::

    make

   This checks the dependencies, compiles the Cython extensions, and then installs RMG-Py into the active environment in "editable" mode,
   so that changes you make to the Python source code take effect without reinstalling.
   Repeat this step if you make another conda environment, or after you update or edit any of the compiled code.

   The Cython extensions are built in parallel, using up to 8 of the available CPUs by default.
   To change the number of simultaneous jobs (e.g. to use less memory), set the ``RMG_BUILD_JOBS`` environment variable::

    RMG_BUILD_JOBS=2 make

   Note that ``make -j`` does not affect this.
   If you run ``python setup.py build_ext --inplace`` directly, you can also add ``--parallel N``,
   but that only controls the C compilation step, not the translation from Cython to C.

#. Check that it works by running a small example.

   Installing RMG-Py makes the ``rmg.py`` and ``Arkane.py`` commands available from any folder, whenever the environment is active.
   There is no need to change your ``PATH``.
   Make a new folder outside ``RMG-Py``, copy the minimal example into it, and run it from there
   (replace ``YourFolder`` with the path leading to ``RMG-Py``)::

    mkdir rmg_test
    cd rmg_test
    cp YourFolder/RMG-Py/examples/rmg/minimal/input.py .
    rmg.py input.py

   It should take less than a minute or so, and you should see ``MODEL GENERATION COMPLETED`` near the end of the output.
   The results will be in the same folder as the input file.

#. **Optional (Recommended)**: Install and Link Julia dependencies.

    Installing Julia and ReactionMechanismSimulator.jl (RMS) will enable all the features in RMG that require RMS-based reactors,
    as well as using ``method='ode'`` when solving the Master Equation with Arkane.
    Note that installing RMS has sometimes caused errors when running Cantera; this should not affect normal RMG use, but if you wish to run Cantera simulations you might need to use a separate conda environment without RMS in it.

    With your conda environment active, go back to the RMG-Py folder and run the following: ::

     source install_rms.sh

    If you do not have Julia, the script stops and tells you which commands to run to install Julia and Juliaup.
    After installing them, restart your terminal, activate the conda environment, return to the RMG-Py folder, and run the script again.
    Repeat until it reports::

     ✅ ReactionMechanismSimulator is successfully installed!

    The script asks you to confirm which conda environment to install into, and then downloads and compiles several hundred Julia packages.
    This took about 4 minutes on a fast laptop, and may take considerably longer on other computers.

    Do not be alarmed by lines such as ``ERROR: Method overwriting is not permitted during Module precompilation``, as long as you get the success message above.
    They mean that Julia cannot save a compiled copy of RMS and some of the packages it uses, so it has to compile them each time they are loaded.
    Expect RMG to pause, perhaps for a minute or so, whenever it first needs RMS.

    **Advanced Usage**:
    The ``install_rms.sh`` script has options, that can be set as environment variables or variables to the script.
    By default, it installs the latest release of the ``for_rmg`` branch of RMS, from `the official GitHub fork <https://github.com/ReactionMechanismGenerator/ReactionMechanismSimulator.jl/branches>`_, which is recommended for most users.
    To install a different branch (from the same github repository) specify ``RMS_BRANCH``.
    The default installation mode is ``standard``, which prompts the user to confirm their conda environment.
    In an automated workflow (eg. CI/CD), you may wish to set ``RMS_INSTALLER`` to ``continuous`` to skip the prompt.
    If you set ``RMS_INSTALLER`` to ``developer`` then it will link to a local version of RMS,
    so you must also specify ``RMS_PATH`` to point to your local clone of the ReactionMechanismSimulator.jl repository.
    Example usage: ::

     export RMS_BRANCH=for_rmg
     export RMS_INSTALLER=continuous
     source install_rms.sh

    or ::

     RMS_INSTALLER=developer RMS_PATH=$HOME/Code/ReactionMechanismSimulator.jl source install_rms.sh


You may now use RMG-Py, Arkane, as well as any of the :ref:`Standalone Modules <modules>` included in the RMG-Py package.
For more information about using conda, please check out the `conda user guide <https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html>`_.


Debugging
=========

If you wish to debug using the (very helpful) debugger in `VSCode <https://code.visualstudio.com>`_,
here is an example launch configuration to put in your ``launch.json`` file,
which can be found in the ``.vscode`` folder.
You might have to edit them slightly to match your exact paths. Specifically, 
you will need ``/opt/miniconda3/envs/rmg_env`` to point to where your conda environment is located.

This configuration will allow you to debug the rms_constant_V example, running through
python. ::

        {
            "name": "Python: rmg.py rms_constant_V",
            "type": "python",
            "request": "launch",
            "cwd": "${workspaceFolder}/",
            "program": "rmg.py",
            "python": "/opt/miniconda3/envs/rmg_env/bin/python",
            "args": [
                "examples/rmg/rms_constant_V/input.py",
            ],
            "console": "integratedTerminal",
            "env": {
                "PATH": "/opt/miniconda3/envs/rmg_env/bin:${env:PATH}",
                "PYTHONPATH": "${workspaceFolder}/",
            }
        },

This configuration will allow you to debug a subset of the unit tests.
Open one of the many test files named ``*Test.py`` in ``test/rmgpy`` before you launch it::

        {
            "name": "Python: pytest Current File",
            "type": "python",
            "request": "launch",
            "program": "/opt/miniconda3/envs/rmg_env/bin/pytest",
            "python": "/opt/miniconda3/envs/rmg_env/bin/python",
            "args": [
                "--capture=no",
                "--verbose",
                "${file}"
            ],
            "console": "integratedTerminal",
            "env": {
                "PATH": "/opt/miniconda3/envs/rmg_env/bin:${env:PATH}",
                "PYTHONPATH": "${workspaceFolder}/",
            },
        },

This configuration will allow you to debug running all the database tests.::

        {
            "name": "Test RMG-database",
            "type": "python",
            "request": "launch",
            "program": "/opt/miniconda3/envs/rmg_env/bin/pytest",
            "python": "/opt/miniconda3/envs/rmg_env/bin/python",
            "args": [
                "--capture=no",
                "--verbose",
                "${workspaceFolder}/test/database/databaseTest.py"
            ],
            "console": "integratedTerminal",
            "env": {
                "PATH": "/opt/miniconda3/envs/rmg_env/bin:${env:PATH}",
                "PYTHONPATH": "${workspaceFolder}/",
            },
        },

This configuration will allow you to use the debugger breakpoints inside unit tests being run by the pytest framework::

        {
            "name": "Python: Debug Tests",
            "type": "python",
            "request": "launch",
            "program": "${file}",
            "purpose": ["debug-test"],
            "python": "/opt/miniconda3/envs/rmg_env/bin/python",
            "console": "integratedTerminal",
            "justMyCode": false,
            "env": {"PYTEST_ADDOPTS": "--no-cov",} // without disabling coverage VS Code doesn't stop at breakpoints while debugging because pytest-cov is using the same technique to access the source code being run
          }

See more about testing in VSCode in the :ref:`Testing in VSCode <vscode_testing>` section below.

Test Suite
==========

There are a number of basic tests you can run on the newly installed RMG.  It is recommended to run them regularly to ensure the code and databases are behaving normally.
Make sure that the environment is active before running the tests: ``conda activate rmg_env``.

#. **Unit test suite**: this will run all the unit tests in the ``rmgpy`` and ``arkane`` packages ::

    cd RMG-Py
    make test
    
#. **Functional test suite**: this will run all the functional tests in the ``rmgpy`` and ``arkane`` packages ::

    cd RMG-Py
    make test-functional


#. **Database test suite**: this will run the database unit tests to ensure that groups, rate rules, and libraries are well-formed ::

    cd RMG-Py
    make test-database

Some of the tests write files into the ``RMG-Py`` and ``RMG-database`` folders, and do not always restore them exactly
(for example, ``RMG-database/input/surface/libraries/metal.py`` gets reformatted).
Check ``git status`` in both folders before you commit any changes.


.. _vscode_testing:

Testing in VSCode
=================

Once you have the Python extension installed and a Python file open within the editor, 
a test beaker icon will be displayed on the VS Code Activity bar. 
The beaker icon is for the Test Explorer view. When opening the Test Explorer, 
you will see a Configure Tests button if you don't have a test framework enabled.
Once you select Configure Tests, you will be prompted to select a test framework 
(**select `pytest`**)
and a folder containing the tests
(**select `test`**).
To configure the rest of the settings, find the ``settings.json`` file in your ``.vscode`` folder.
You can use the following settings to configure the pytest framework::

    "python.testing.pytestEnabled": true,
    "python.testing.pytestPath": "python -m pytest",
    "python.testing.pytestArgs": [
        "--ignore", "test/regression",
        "-m", "not functional",
        // "-n", "auto", // number of parallel processes, if you install pytest-xdist
        "test"
    ],

To run the tests, you can click the Run All Tests button in the Test Explorer view.
Learn more at the `Python testing in Visual Studio Code <https://code.visualstudio.com/docs/python/testing>`_ documentation.

If you have installed RMS, any test that uses it has to wait for Julia to compile RMS first, which can take a minute or so.
If you find a better way to do this, or clearer instructions, 
please `update this section <https://github.com/ReactionMechanismGenerator/RMG-Py/edit/main/documentation/source/users/rmg/installation/anacondaDeveloper.rst>`_.


Running Examples
================

A number of basic examples can be run immediately.  Additional example input files can be found in the ``RMG-Py/examples`` folder.  Please read more on :ref:`Example Input Files <examples>` in the documentation.

.. WARNING::
    Each of these commands first deletes everything in its results folder (such as ``RMG-Py/testing/eg1``).
    Copy any earlier results that you want to keep to somewhere else before you run it again.

    
#. **Minimal Example**: this will run an Ethane pyrolysis model.  It should take less than a minute to complete. The results will be in the ``RMG-Py/testing/eg1`` folder::

    cd RMG-Py
    make eg1
    
#. **Hexadiene Example**: this will run a Hexadiene model with pressure dependence and QMTP.  Note that you must have MOPAC installed for this to run. The results will be in the ``RMG-Py/testing/eg2`` folder::

    cd RMG-Py
    make eg2
    
#. **Liquid Phase Example**: this will run a liquid phase RMG model.  The results will be in the ``RMG-Py/testing/eg3`` folder ::

    cd RMG-Py
    make eg3
    
#. **ThermoEstimator Example**: this will run the :ref:`Thermo Estimation Module <thermoModule>` on a few molecules. Note that you must have MOPAC installed for this to run completely. The results will be in the ``RMG-Py/testing/eg4`` folder ::

    cd RMG-Py
    make eg4

#. **RMS Constant Volume Example**: this will run a constant volume reactor using the ReactionMechanismSimulator.jl package. Note that you must have Julia and ReactionMechanismSimulator.jl installed for this to run completely. The results will be in the ``RMG-Py/testing/eg8`` folder ::

    cd RMG-Py
    make eg8


Building Documentation
======================
To build the documentation (to test that you have it right before pushing to GitHub) you will need to install sphinx::

    conda activate rmg_env
    conda install sphinx

Then you can build the documentation::

    make documentation
