.. _updatingSourceCode:

*******************************
Updating the RMG-Py Source Code
*******************************

It is recommended to keep yourself up to date with the latest patches and bug fixes by RMG developers,
which is maintained on the official repository at https://github.com/ReactionMechanismGenerator/RMG-Py/ 
You can view the latest changes by viewing the commits tab on the repository.  
To update your source code, you can "pull" the latest changes from the official repo by typing the following command in the
Command Prompt ::

    cd RMG-Py
    git pull git@github.com:ReactionMechanismGenerator/RMG-Py.git main

If you are not using ``ssh`` (yet), it is still possible to pull the code using
``https``::
    
    git pull https://github.com/ReactionMechanismGenerator/RMG-Py.git main

We also recommend updating the RMG-database regularly.  The repo itself can be found at https://github.com/ReactionMechanismGenerator/RMG-database/ ::

    cd RMG-database
    git pull git@github.com:ReactionMechanismGenerator/RMG-database.git main

Again, for those (still) using ``https``, the command is instead::

    git pull https://github.com/ReactionMechanismGenerator/RMG-database.git main

After updating RMG-Py you must compile it again, or you will keep running the old version of any compiled code.
Activate your conda environment, and run ``make``::

    conda activate rmg_env
    cd RMG-Py
    make

This only recompiles what has changed, and warns you if some of the main dependencies are missing.
If the dependencies listed in ``environment.yml`` have changed, either update your environment before running ``make``::

    conda env update -n rmg_env -f environment.yml

or (often better) make a new one, by following the :ref:`installation instructions <anacondaDeveloper>` from the step that creates the environment.

If you use RMS, we also recommend updating it, by running its installation script again with the environment active::

    cd RMG-Py
    source install_rms.sh

For more information about how to use the Git workflow to make changes to the source code, please
refer to the handy `Git Tutorial <https://git-scm.com/docs/gittutorial>`_

For information on updating your local repository from ``https`` to ``ssh``,
please see `Managing remote repositories
<https://docs.github.com/en/get-started/git-basics/managing-remote-repositories>`_
