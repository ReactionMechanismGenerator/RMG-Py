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

import os

from rmgpy import settings
from rmgpy.data.surface import MetalDatabase
from rmgpy.data.base import Entry
from rmgpy.exceptions import DatabaseError
from rmgpy.quantity import Energy, SurfaceConcentration
import pytest


class TestMetalDatabase:
    def setup_class(self):
        self.database = MetalDatabase()
        self.database.load(os.path.join(settings["database.directory"], "surface"))

    def teardown_class(self):
        """
        Reset the database & parameters
        """
        import rmgpy.data.rmg

        rmgpy.data.rmg.database = None

    def test_load_metal_library(self):
        """Test we can obtain metal parameters from a library"""

        test_entry = Entry(
            index=1,
            label="Pt111",
            binding_energies={
                "H": Energy(-2.75367887e00, "eV/molecule"),
                "C": Energy(-7.02515507e00, "eV/molecule"),
                "N": Energy(-4.63224568e00, "eV/molecule"),
                "O": Energy(-3.81153179e00, "eV/molecule"),
            },
            surface_site_density=SurfaceConcentration(2.483e-09, "mol/cm^2"),
            facet="111",
            metal="Pt",
            short_desc="fcc",
            long_desc="""
        Calculated by Katrin Blondal and Bjarne Kreitz at Brown University
            """,
        )

        assert repr(self.database.get_binding_energies(test_entry.label)) == repr(test_entry.binding_energies)
        assert repr(self.database.get_surface_site_density(test_entry.label)) == repr(test_entry.surface_site_density)

    def test_write_entry_to_database(self, tmp_path):
        """
        Test we can add an entry to the database, save it, and load it back.

        The database is saved to a new temporary folder, so that running the tests does not
        modify RMG-database.
        """
        test_entry = Entry(
            index=100,
            label="Me111",
            binding_energies={
                "H": Energy(-1.0, "eV/molecule"),
                "C": Energy(-2.0, "eV/molecule"),
                "N": Energy(-3.0, "eV/molecule"),
                "O": Energy(-4.0, "eV/molecule"),
            },
            surface_site_density=SurfaceConcentration(2.5e-09, "mol/cm^2"),
            facet="111",
            metal="Me",
            short_desc="fcc",
            long_desc="""
        Test
            """,
        )

        # use a separate database, so that the other tests don't see the new entry
        database = MetalDatabase()
        database.load(os.path.join(settings["database.directory"], "surface"))
        database.add_entry(test_entry)

        # test to see if the entry was added
        assert repr(database.get_binding_energies(test_entry.label)) == repr(test_entry.binding_energies)
        assert repr(database.get_surface_site_density(test_entry.label)) == repr(test_entry.surface_site_density)

        # write the database to a folder that doesn't exist yet, and read it back
        save_path = str(tmp_path / "surface")
        database.save(save_path)
        saved_database = MetalDatabase()
        saved_database.load(save_path)

        # test that the new entry and all the existing ones were written correctly
        entries = database.libraries["surface"].entries
        saved_entries = saved_database.libraries["surface"].entries
        assert set(saved_entries) == set(entries)
        assert len(saved_entries) == len(self.database.libraries["surface"].entries) + 1
        for label, entry in entries.items():
            saved_entry = saved_entries[label]
            assert saved_entry.metal == entry.metal
            assert saved_entry.facet == entry.facet
            assert {element: energy.value_si for element, energy in saved_entry.binding_energies.items()} == pytest.approx(
                {element: energy.value_si for element, energy in entry.binding_energies.items()}
            )
            # the densities are around 1e-5 mol/m^2, so turn off pytest's default absolute tolerance of 1e-12
            assert saved_entry.surface_site_density.value_si == pytest.approx(
                entry.surface_site_density.value_si, rel=1e-9, abs=0
            )

    def test_load_from_label(self):
        """Test we can obtain metal parameters from a string"""

        test_pt111 = "Pt111"
        assert self.database.get_binding_energies(test_pt111) is not None

        test_notexistent = "Pt000"
        with pytest.raises(DatabaseError):
            self.database.get_binding_energies(test_notexistent)

    def test_load_all_entries_on_one_metal(self):
        """Test we can load all entries from the database on one metal"""

        assert len(self.database.get_all_entries_on_metal("Pt")) >= 2
        assert len(self.database.get_all_entries_on_metal("Ni")) >= 2
        assert len(self.database.get_all_entries_on_metal("Co")) >= 2
