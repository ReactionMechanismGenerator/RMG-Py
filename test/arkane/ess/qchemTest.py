#!/usr/bin/env python3

###############################################################################
#                                                                             #
# RMG - Reaction Mechanism Generator                                          #
#                                                                             #
# Copyright (c) 2002-2023 Prof. William H. Green (whgreen@mit.edu),           #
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

"""
This module contains unit tests of the :mod:`arkane.ess.qchem` module.
"""

import logging
import os


from rmgpy.statmech import (
    IdealGasTranslation,
    LinearRotor,
    NonlinearRotor,
    HarmonicOscillator,
    HinderedRotor,
)

from arkane.ess.qchem import QChemLog
from arkane.exceptions import LogError
import pytest


class QChemLogTest:
    """
    Contains unit tests for the qchem module, used for parsing QChem log files.
    """

    @classmethod
    def setup_class(cls):
        """
        A method that is run before all unit tests in this class.
        """
        cls.data_path = os.path.join(os.path.dirname(os.path.dirname(__file__)), "..", "..", "arkane", "data", "qchem")

    def test_check_for_errors(self):
        """
        Uses a QChem log file that reached to maximum number of optimization cycles
        to test if errors are properly parsed.
        """
        with pytest.raises(LogError):
            QChemLog(os.path.join(self.data_path, "formyl_azide.out"))

    def test_number_of_atoms_from_qchem_log(self):
        """
        Uses QChem log files to test that
        number of atoms can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        assert log.get_number_of_atoms() == 10
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        assert log.get_number_of_atoms() == 2

    def test_energy_from_qchem_log(self):
        """
        Uses QChem log files to test that
        molecular energies can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        assert abs(log.load_energy() - -310896203.5432524) < 1e-7
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        assert abs(log.load_energy() - -297402545.0217114) < 1e-7
        log = QChemLog(os.path.join(self.data_path, "CH4_sp.out"))
        assert abs(log.load_energy() - -106356735.53661588) < 1e-7

    def test_zero_point_energy_from_qchem_log(self):
        """
        Uses QChem log files to test that
        zero point energies can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        assert abs(log.load_zero_point_energy() - 228785.304) < 1e-3
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        assert abs(log.load_zero_point_energy() - 13476.664) < 1e-3
        log = QChemLog(os.path.join(self.data_path, "formyl_azide.out"), check_for_errors=False)
        assert abs(log.load_zero_point_energy() - 83014.744) < 1e-3

    def test_load_vibrations_from_qchem_log(self):
        """
        Uses QChem log files to test that
        molecular energies can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        assert len(conformer.modes[2]._frequencies.value) == 24
        assert conformer.modes[2]._frequencies.value[5] == 881.79
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        assert len(conformer.modes[2]._frequencies.value) == 1
        assert conformer.modes[2]._frequencies.value == 2253.16

    def test_load_npropyl_modes_from_qchem_log(self):
        """
        Uses a QChem log file for npropyl to test that its
        molecular modes can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        conformer, unscaled_frequencies = log.load_conformer()

        assert len([mode for mode in conformer.modes if isinstance(mode, IdealGasTranslation)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, NonlinearRotor)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, HarmonicOscillator)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, HinderedRotor)]) == 0

    def test_spin_multiplicity_from_qchem_log(self):
        """
        Uses QChem log files to test that
        molecular degrees of freedom can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        assert conformer.spin_multiplicity == 2
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        assert conformer.spin_multiplicity == 1

    def test_load_co_modes_from_qchem_log(self):
        """
        Uses a QChem log file for CO to test that its
        molecular degrees of freedom can be properly read.
        """
        log = QChemLog(os.path.join(self.data_path, "co.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        E0 = log.load_energy()

        assert len([mode for mode in conformer.modes if isinstance(mode, IdealGasTranslation)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, LinearRotor)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, NonlinearRotor)]) == 0
        assert len([mode for mode in conformer.modes if isinstance(mode, HarmonicOscillator)]) == 1
        assert len([mode for mode in conformer.modes if isinstance(mode, HinderedRotor)]) == 0

    def test_load_negative_frequency(self):
        """
        Load an imaginary frequency from a QChem output file.
        """
        log = QChemLog(os.path.join(self.data_path, "ts004630.log"))
        imaginary_freq = log.load_negative_frequency()
        assert imaginary_freq == -647.47

        # verify that an error is raised if there are no negative frequencies
        with pytest.raises(LogError):
            log = QChemLog(os.path.join(self.data_path, "npropyl.out"))
            imaginary_freq = log.load_negative_frequency()

    def test_load_conformer_drops_all_imaginary_frequencies(self):
        """
        Load a QChem TS frequency log with two imaginary modes (the CH4 + OH reaction mode
        and a small OH torsion) and check that neither ends up in the harmonic oscillator.
        """
        log = QChemLog(os.path.join(self.data_path, "ts_CH4_OH_freq.out"))
        conformer, unscaled_frequencies = log.load_conformer()
        frequencies = conformer.modes[2]._frequencies.value
        # 7 atoms: 3N - 6 = 15 modes, of which 2 are imaginary
        assert len(frequencies) == 13
        assert min(frequencies) == 345.52
        assert len(unscaled_frequencies) == 13
        assert min(unscaled_frequencies) == 345.52
        # the reaction mode is still available as the TS imaginary frequency
        assert log.load_negative_frequency() == -1278.98

    def test_load_conformer_warns_about_dropped_imaginary_frequencies(self, caplog):
        """
        Check that a warning naming the additional imaginary frequency is logged
        when a QChem log has more than one imaginary mode.
        """
        log = QChemLog(os.path.join(self.data_path, "ts_CH4_OH_freq.out"))
        with caplog.at_level(logging.WARNING):
            log.load_conformer()
        warnings = [record.getMessage() for record in caplog.records if record.levelno == logging.WARNING]
        assert len(warnings) == 1
        assert "2 imaginary frequencies" in warnings[0]
        assert "[-16.54]" in warnings[0]

    def test_load_conformer_single_imaginary_frequency(self, caplog):
        """
        Load a QChem TS frequency log with a single imaginary mode and check
        that only that mode is removed, without a warning.
        """
        log = QChemLog(os.path.join(self.data_path, "ts004630.log"))
        with caplog.at_level(logging.WARNING):
            conformer, unscaled_frequencies = log.load_conformer()
        assert not [record for record in caplog.records if record.levelno == logging.WARNING]
        frequencies = conformer.modes[2]._frequencies.value
        # 16 atoms: 3N - 6 = 42 modes, of which 1 is imaginary
        assert len(frequencies) == 41
        assert frequencies[0] == 140.85
        assert frequencies[-1] == 3272.89
