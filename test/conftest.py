import multiprocessing

multiprocessing.set_start_method('fork')

from openbabel import pybel

pybel.ob.obErrorLog.SetOutputLevel(0)


def pytest_collection_modifyitems(config, items):
    """
    Skip tests marked ``rms`` (which load Julia and ReactionMechanismSimulator) when juliacall
    is not installed, i.e. when RMG-Py was installed without RMS. Checking for the module does
    not start Julia; that happens only when an ``rms`` test runs.
    """
    import importlib.util

    import pytest

    if importlib.util.find_spec("juliacall") is not None:
        return
    skip_rms = pytest.mark.skip(reason="needs Julia and ReactionMechanismSimulator (juliacall is not installed)")
    for item in items:
        if item.get_closest_marker("rms") is not None:
            item.add_marker(skip_rms)
